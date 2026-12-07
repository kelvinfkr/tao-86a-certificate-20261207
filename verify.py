"""Independently check a rational Tao 86a hat-density certificate with Arb."""

from argparse import ArgumentParser
from dataclasses import dataclass, replace
from fractions import Fraction
from hashlib import sha256
from math import gcd
from pathlib import Path
from typing import NamedTuple
import json
import multiprocessing

from flint import arb, arb_poly, ctx, fmpq, fmpz_poly

PRECISION = 192
ORDER = 28


class Rejected(ValueError):
    """A malformed certificate or a disproved inequality."""


def require(condition, message):
    if not condition:
        raise Rejected(message)


def ball(value):
    if isinstance(value, Fraction):
        return arb(fmpq(value.numerator, value.denominator))
    return arb(value)


@dataclass(frozen=True)
class Polynomial:
    weight: Fraction
    coefficients: tuple
    brackets: tuple


@dataclass(frozen=True)
class Certificate:
    target: Fraction
    boundary: Fraction
    polynomials: tuple
    nodes: tuple
    masses: tuple
    mass: Fraction


def parse(raw):
    try:
        tokens = iter(raw.decode("ascii").split())
    except UnicodeError as exc:
        raise Rejected("certificate is not ASCII") from exc

    def token():
        field = next(tokens, None)
        require(field is not None, "truncated certificate")
        return field

    def rational():
        try:
            numerator, denominator = map(int, token().split("/"))
        except ValueError as exc:
            raise Rejected("invalid rational token") from exc
        require(denominator > 0, "nonpositive rational denominator")
        return Fraction(numerator, denominator)

    def count(lower, upper):
        value = int(token())
        require(lower <= value <= upper, "invalid token count")
        return value

    try:
        require(token() == "SSSH1", "unknown certificate format")
        target, left, boundary = (rational() for _ in range(3))
        require(0 < left < boundary, "invalid domain cutoffs")
        polynomials = []
        for _ in range(count(1, 1024)):
            weight = rational()
            degree = count(1, 1024)
            coefficients = tuple(int(token()) for _ in range(degree + 1))
            brackets = tuple((rational(), rational()) for _ in range(degree))
            polynomials.append(Polynomial(weight, coefficients, brackets))
        size = count(3, 50000)
        mass = rational()
        nodes = tuple(rational() for _ in range(size))
        masses = tuple(rational() for _ in range(size - 2))
        require(next(tokens, None) is None, "extra tokens in base certificate")
    except ValueError as exc:
        if isinstance(exc, Rejected):
            raise
        raise Rejected("broken certificate encoding") from exc
    return Certificate(target, boundary, tuple(polynomials), nodes, masses, mass)


def polynomial_value(coefficients, point):
    value = Fraction(0)
    for coefficient in coefficients:
        value = value * point + coefficient
    return value


def validate(certificate):
    boundary, nodes, masses = certificate.boundary, certificate.nodes, certificate.masses
    require(certificate.target > 0, "target must be positive")
    require(
        0 <= nodes[0] and nodes[-1] <= boundary
        and all(left < right for left, right in zip(nodes, nodes[1:])),
        "nodes outside domain or not strictly increasing",
    )
    require(
        all(mass >= 0 for mass in masses) and sum(masses) == certificate.mass > 0,
        "inconsistent or negative hat mass",
    )

    roots = []
    seen = set()
    leading_coefficients = []
    for polynomial in certificate.polynomials:
        coefficients, weight = polynomial.coefficients, polynomial.weight
        require(weight > 0 and coefficients[0] > 0, "invalid polynomial weight or lead")
        require(gcd(*coefficients) == 1 and coefficients not in seen, "nonprimitive or duplicate polynomial")
        seen.add(coefficients)
        leading_coefficients.append((weight, coefficients[0]))
        previous = None
        for lower, upper in polynomial.brackets:
            require(
                0 <= lower <= upper <= boundary and (previous is None or previous < lower),
                "root brackets must be disjoint and lie in the domain",
            )
            first = polynomial_value(coefficients, lower)
            last = polynomial_value(coefficients, upper)
            if lower == upper:
                require(first == 0, "incorrect exact root")
            else:
                require(first * last < 0, "root bracket lacks a strict sign change")
            previous = upper
            roots.append(Root(weight, lower, upper))

    heights = (
        Fraction(0),
        *(2 * mass / (right - left) for mass, left, right in zip(masses, nodes, nodes[2:])),
        Fraction(0),
    )
    slopes = [
        (value_right - value_left) / (right - left)
        for left, right, value_left, value_right in zip(nodes, nodes[1:], heights, heights[1:])
    ]
    jumps = [right - left for left, right in zip([Fraction(0), *slopes], [*slopes, Fraction(0)])]
    require(sum(jumps) == sum(c * x for c, x in zip(jumps, nodes)) == 0, "invalid zeroth or first jump moment")
    require(sum(c * x**2 for c, x in zip(jumps, nodes)) == 2 * certificate.mass, "invalid second jump moment")
    hats = [(x, jump) for x, jump in zip(nodes, jumps) if jump]
    degree_sum = sum(root.weight for root in roots)
    require(2 * certificate.mass + degree_sum < boundary, "certificate cannot use the prescribed right-tail cutoff")
    return hats, roots, leading_coefficients


def add_extra(raw, extras):
    certificate = parse(raw)
    require(type(extras["target"]) in (str, int), "extra target must be exact")
    extra_target = Fraction(extras["target"])
    require(extra_target >= certificate.target, "extra target weakens the base certificate")
    polynomials = list(certificate.polynomials)
    for extra in extras["added"]:
        require(type(extra["weight"]) in (str, int), "extra weight must be exact")
        coefficients = tuple(extra["coefficients"])
        require(len(coefficients) >= 2 and all(type(value) is int for value in coefficients), "invalid extra coefficients")
        # Isolate from the exact integer polynomial. Arb roots only suggest the
        # rational bounds. The unified exact sign checker accepts the brackets.
        brackets = []
        denominator = 2**110
        for root, multiplicity in fmpz_poly(list(reversed(coefficients))).complex_roots():
            require(multiplicity == 1 and root.imag == 0, "extra polynomial has a non-simple or nonreal root")
            scaled = root.real * denominator
            low = int(scaled.lower().floor().unique_fmpz())
            high = int(scaled.upper().ceil().unique_fmpz())
            brackets.append((Fraction(low, denominator), Fraction(high, denominator)))
        polynomials.append(Polynomial(Fraction(extra["weight"]), coefficients, tuple(sorted(brackets))))
    return Certificate(extra_target, certificate.boundary, tuple(polynomials), certificate.nodes, certificate.masses, certificate.mass)


class Root(NamedTuple):
    weight: Fraction
    lower: Fraction
    upper: Fraction


def energy_rows(task):
    positions, jumps, start, end = task
    ctx.prec = PRECISION
    coordinates = list(map(ball, positions))
    strengths = list(map(ball, jumps))
    total = arb(0)
    for i in range(start, end):
        row = arb(0)
        anchor = coordinates[i]
        for j in range(i + 1, len(coordinates)):
            distance = coordinates[j] - anchor
            # The quartic polynomial contribution is subtracted from the exact
            # second jump moment only once, in energy().
            row += strengths[j] * (distance**4 * distance.log())
        total += strengths[i] * row
    return tuple(tuple(map(int, value.man_exp())) for value in (total.lower(), total.upper()))


def energy(hats, mass, workers=1):
    positions, jumps = zip(*hats)
    size = len(positions)
    if workers == 1:
        records = [energy_rows((positions, jumps, 0, size))]
    else:
        with multiprocessing.Pool(workers) as pool:
            records = pool.map(
                energy_rows,
                [(positions, jumps, i, min(i + 192, size)) for i in range(0, size, 192)],
            )
    total = sum(arb(low).union(arb(high)) for low, high in records)
    return total / (12 * ball(mass)) - 25 * ball(mass) / 12


def point_margin(point, hats, roots, constant):
    result = ball(point) + constant
    for x, jump in hats:
        t = ball(point - x)
        if t != 0:
            result -= ball(2 * jump) * t*t*(abs(t).log()/2 - arb(3)/4)
    for root in roots:
        if root.lower <= point <= root.upper:
            raise Rejected("point overlaps a root bracket")
        distance = ball(point - root.upper).union(ball(point - root.lower))
        result -= ball(root.weight) * abs(distance).log()
    return result


def add_far(coefficients, difference, radius, scale, is_root):
    magnitude = abs(difference)
    power = -ball(radius) / difference
    log_distance = magnitude.log()
    ratio = power.abs_upper()
    if is_root:
        coefficients[0] += scale * log_distance
        power_term = -scale
        for k in range(1, ORDER + 1):
            power_term *= power
            coefficients[k] += power_term / k
        return (power_term * power).abs_upper() / ((ORDER + 1) * (1 - ratio))

    h = ball(radius)
    coefficients[0] += scale * difference**2 * (log_distance/2 - arb(3)/4)
    coefficients[1] += scale * h * difference * (log_distance - 1)
    coefficients[2] += scale * h**2 * log_distance / 2
    power_term = -scale * h**2
    for k in range(3, ORDER + 1):
        power_term *= power
        coefficients[k] += power_term / (k * (k - 1) * (k - 2))
    return (power_term * power).abs_upper() / ((ORDER + 1) * ORDER * (ORDER - 1) * (1 - ratio))


def near_hat(coefficients, difference, radius, scale):
    width = ball(radius)
    d = ball(difference)
    distance = abs(difference)
    if distance > radius:
        # G'' = log|t|, monotone in |t|. A lower last coefficient is valid
        # regardless of where the second-order Taylor remainder is attained.
        curvature_radius = distance - radius if scale > 0 else distance + radius
        coefficients[0] += scale * d**2 * (abs(d).log()/2 - arb(3)/4)
        coefficients[1] += scale * width * d * (abs(d).log() - 1)
        coefficients[2] += (scale * ball(curvature_radius).log() * width**2 / 2).lower()
    else:
        # Split off the exact quadratic in y. For |v|<=2,
        # -1 <= v^2 log|v| <= 3, with the continuous value 0 at zero.
        quadratic = scale * (width.log()/2 - arb(3)/4)
        coefficients[0] += quadratic * d**2 + (scale * width**2 * (-1 if scale > 0 else 3) / 2).lower()
        coefficients[1] += quadratic * 2 * d * width
        coefficients[2] += quadratic * width**2


def near_root(coefficients, center, radius, root):
    scale = ball(-root.weight)
    if root.lower > center + radius or root.upper < center - radius:
        first = abs(center - root.lower)
        second = abs(center - root.upper)
        magnitude = ball(first).union(ball(second))
        distance = magnitude if center > root.upper else -magnitude
        width = ball(radius)
        coefficients[0] += scale * magnitude.log()
        coefficients[1] += scale * width / distance
        max_distance = ball(max(first, second) + radius)
        coefficients[2] += (-scale * (width / max_distance)**2 / 2).lower()
    else:
        max_distance = ball(max(abs(center - root.lower), abs(center - root.upper)) + radius)
        coefficients[0] += (scale * max_distance.log()).lower()


def lower_polynomial(coefficients):
    linear = coefficients[1]
    quadratic = coefficients[2].lower()
    midpoint = linear.mid().abs_upper()
    # Minimise the point-coefficient quadratic, then charge interval
    # uncertainty and the entire contribution of powers at least three.
    if quadratic > 0 and 2 * quadratic > midpoint:
        variable_part = -midpoint**2 / (4 * quadratic)
    else:
        variable_part = quadratic - midpoint
    high_degree_charge = sum(c.abs_upper() for c in coefficients[3:])
    return (coefficients[0] + variable_part - linear.rad().abs_upper() - high_degree_charge).lower()


def verify_cover(lower, upper, hats, roots, constant, max_depth=38):
    require(lower < upper, "empty domain")
    half = arb(1) / 2
    changes = (arb_poly([-half, half]), arb_poly([half, half]))
    stack = [(lower, upper, arb_poly([constant + ball((lower + upper)/2), ball((upper - lower)/2)]), hats, roots, 0)]
    leaves = 0
    minimum = None
    while stack:
        left, right, polynomial, pending_hats, pending_roots, depth = stack.pop()
        center, radius = (left + right)/2, (right - left)/2
        coefficients = polynomial.coeffs()
        coefficients.extend(arb(0) for _ in range(ORDER + 1 - len(coefficients)))
        still_hats = []
        for position, jump in pending_hats:
            difference = center - position
            if abs(difference) > 4 * radius:
                error = add_far(coefficients, ball(difference), radius, ball(-2 * jump), False)
                coefficients[0] -= error.abs_upper()
            else:
                still_hats.append((position, jump))
        still_roots = []
        for root in pending_roots:
            difference = ball(center - root.upper).union(ball(center - root.lower))
            if min(abs(center - root.upper), abs(center - root.lower)) > 4 * radius and not (root.lower <= center <= root.upper):
                error = add_far(coefficients, difference, radius, ball(-root.weight), True)
                coefficients[0] -= error.abs_upper()
            else:
                still_roots.append(root)

        full = coefficients.copy()
        for position, jump in still_hats:
            near_hat(full, center - position, radius, ball(-2 * jump))
        for root in still_roots:
            near_root(full, center, radius, root)
        lowest = lower_polynomial(full)
        if lowest > 0:
            leaves += 1
            if minimum is None or lowest < minimum:
                minimum = lowest
            continue
        if depth >= max_depth:
            raise Rejected(f"interval cover unresolved at [{left}, {right}]")
        polynomial = arb_poly(coefficients)
        stack.append((center, right, polynomial(changes[1]), still_hats, still_roots, depth + 1))
        stack.append((left, center, polynomial(changes[0]), still_hats, still_roots, depth + 1))
    return leaves, minimum


def verify(certificate, workers=1, point=None, interval=None):
    ctx.prec = PRECISION
    hats, roots, leading_coefficients = validate(certificate)
    self_energy = energy(hats, certificate.mass, workers)
    constant = self_energy - ball(certificate.target)
    constant -= sum(ball(weight) * arb(lead).log() for weight, lead in leading_coefficients)
    if point is not None:
        margin = point_margin(point, hats, roots, constant)
        return {"point": str(point), "margin": str(margin), "negative": bool(margin < 0)}
    boundary = certificate.boundary
    tail = ball(boundary) + constant - ball(2 * certificate.mass + sum(root.weight for root in roots)) * ball(boundary).log()
    require(tail > 0, "right tail could not be enclosed strictly above target")
    lower, upper = interval if interval is not None else (Fraction(0), boundary)
    require(0 <= lower < upper <= boundary, "partial interval falls outside certified domain")
    leaves, minimum = verify_cover(lower, upper, hats, roots, constant)
    return {
        "coverage": [str(lower), str(upper)],
        "full_domain": interval is None,
        "target": str(certificate.target),
        "roots": len(roots),
        "knots": len(hats),
        "leaves": leaves,
        "energy_over_mass": str(self_energy),
        "tail_margin": str(tail),
        "cover_margin": str(minimum),
    }


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("certificate", type=Path)
    p.add_argument("--extras", type=Path, help="LaVerdi-format JSON with target and additional polynomials")
    p.add_argument("--target", type=Fraction, help="override target to test a stronger claim")
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--interval", type=Fraction, nargs=2)
    p.add_argument("--point", type=Fraction, help="enclose the margin at a rational point; no global conclusion")
    args = p.parse_args()
    ctx.prec = PRECISION
    if not 1 <= args.workers <= 16:
        p.error("--workers must be between 1 and 16")
    if args.interval is not None and args.point is not None:
        p.error("choose --interval or --point")
    try:
        raw = args.certificate.read_bytes()
        extras = args.extras.read_bytes() if args.extras else None
        certificate = add_extra(raw, json.loads(extras)) if extras is not None else parse(raw)
        if args.target is not None:
            certificate = replace(certificate, target=args.target)
        report = verify(certificate, args.workers, args.point, args.interval)
        report["sha256"] = sha256(raw).hexdigest()
        if extras is not None:
            report["extras_sha256"] = sha256(extras).hexdigest()
        print(json.dumps(report, indent=2))
        return 1 if report.get("negative") else 0
    except (OSError, ValueError, TypeError, KeyError) as exc:
        p.exit(2, f"REJECTED: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
