#!/usr/bin/env python3
"""Independent SSSH1 audit. Python exact rationals and python-flint Arb."""
import argparse
import hashlib
import json
import math
import re
from dataclasses import dataclass, replace
from fractions import Fraction as Q
from pathlib import Path

import flint
from flint import arb, ctx, fmpq, fmpz_poly

CANDIDATE = Q("1.802224680638")
CALIBRATION = Q("1.802224680637")
PUBLIC = Q("1.8022246805")
WITNESS = Q(7196118336794831, 26843545600000000)
ORDER = 24
FLOOR = Q(1, 2**63)
LIBRARY = Path(__file__).resolve().parent
FROZEN = LIBRARY.parent
FRESH = FROZEN / "parent"


def require(test, message):
    if not test:
        raise ValueError(message)


def ball(x):
    if isinstance(x, Q):
        return arb(fmpq(x.numerator, x.denominator))
    return arb(x)


def hull(lo, hi):
    return ball(lo).union(ball(hi))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


@dataclass(frozen=True)
class Polynomial:
    coeff: tuple
    weight: Q
    roots: tuple


@dataclass(frozen=True)
class Certificate:
    target: Q
    left: Q
    right: Q
    polys: tuple
    nodes: tuple
    masses: tuple
    mass: Q


def parse(tokens):
    tokens = iter(tokens)

    def integer():
        token = next(tokens, "")
        require(re.fullmatch(r"-?(0|[1-9][0-9]*)", token), "invalid integer")
        return int(token)

    def rational():
        token = next(tokens, "")
        require(re.fullmatch(r"-?(0|[1-9][0-9]*)/[1-9][0-9]*", token),
                "invalid rational")
        return Q(token)

    require(next(tokens, "") == "SSSH1", "invalid marker")
    target, left, right = rational(), rational(), rational()
    count = integer()
    require(count > 0, "invalid polynomial count")
    polys = []
    for _ in range(count):
        weight, degree = rational(), integer()
        require(degree >= 1, "invalid degree")
        coeff = tuple(integer() for _ in range(degree + 1))
        brackets = tuple((rational(), rational()) for _ in range(degree))
        polys.append(Polynomial(coeff, weight, brackets))
    n, mass = integer(), rational()
    require(n >= 3, "too few nodes")
    nodes = tuple(rational() for _ in range(n))
    masses = tuple(rational() for _ in range(n - 2))
    require(next(tokens, None) is None, "trailing tokens")
    return Certificate(target, left, right, tuple(polys), nodes, masses, mass)


def eval_poly(coeff, x):
    result = Q(0)
    for c in coeff:
        result = result * x + c
    return result


def validate(cert):
    require(cert.target > 0 and 0 < cert.left < cert.right, "invalid header")
    require(0 <= cert.nodes[0] < cert.nodes[-1] <= cert.right, "invalid support")
    require(all(a < b for a, b in zip(cert.nodes, cert.nodes[1:])), "node order")
    require(all(m >= 0 for m in cert.masses), "negative hat mass")
    require(len(cert.masses) == len(cert.nodes) - 2, "invalid masses count")
    require(cert.mass > 0 and cert.mass == sum(cert.masses), "declared mass mismatch")
    polys = set()
    for p in cert.polys:
        require(p.weight > 0, "nonpositive polynomial weight")
        require(p.coeff[0] > 0 and math.gcd(*p.coeff) == 1, "nonprimitive or invalid lead")
        require(p.coeff not in polys, "duplicate polynomial")
        polys.add(p.coeff)
        require(len(p.roots) == len(p.coeff) - 1, "root count")
        prev = Q(-1)
        for lo, hi in p.roots:
            require(prev < lo <= hi and 0 <= lo <= hi < cert.right, "root bracket order/domain")
            vlo, vhi = eval_poly(p.coeff, lo), eval_poly(p.coeff, hi)
            require((lo == hi and vlo == 0) or vlo * vhi < 0, "false root bracket")
            prev = hi
    require((1, 0) in polys, "x polynomial missing")
    v = [Q(0)] + [
        2 * m / (r - l) for m, l, r in zip(cert.masses, cert.nodes, cert.nodes[2:])
    ] + [Q(0)]
    slope = [Q(0)] + [
        (y - x) / (r - l)
        for x, y, l, r in zip(v, v[1:], cert.nodes, cert.nodes[1:])
    ] + [Q(0)]
    jumps = tuple((x, b - a) for x, a, b in zip(cert.nodes, slope, slope[1:]) if a != b)
    require([sum(c * x**i for x, c in jumps) for i in range(3)] ==
            [0, 0, 2 * cert.mass], "slope jump moments")
    return jumps


def propose_brackets(coeff):
    """Numerical centers merely propose dyadic brackets. validate checks the exact signs."""
    scale = 2**110
    brackets = []
    for z, multiplicity in fmpz_poly(list(reversed(coeff))).complex_roots():
        require(multiplicity == 1 and z.imag.is_zero(), "extra root is not real and simple")
        if z.real.is_exact():
            m, e = map(int, z.real.man_exp())
            x = Q(m) * Q(2)**e
            if eval_poly(coeff, x) == 0:
                brackets.append((x, x))
                continue
        center = int((z.real.mid() * scale).floor().unique_fmpz())
        brackets.append((Q(center - 1, scale), Q(center + 2, scale)))
    return tuple(sorted(brackets))


def load_parent(parent, metadata):
    with metadata.open() as f:
        spec = json.load(f)
    base = parse(parent.read_text().split())
    added = []
    for item in spec["added"]:
        coeff = tuple(item["coefficients"])
        added.append(Polynomial(coeff, Q(item["weight"]), propose_brackets(coeff)))
    require(Q(spec["target"]) == PUBLIC, "public target mismatch")
    return replace(base, target=CALIBRATION, polys=base.polys + tuple(added))


def energy(jumps, mass):
    """Symmetric off-diagonal log terms plus exact quartic correction."""
    positions = [ball(x) for x, _ in jumps]
    values = [ball(c) for _, c in jumps]
    total = arb(0)
    for i, (x, c) in enumerate(zip(positions, values)):
        row = arb(0)
        for j in range(i):
            d = x - positions[j]
            d2 = d * d
            row += values[j] * d2 * d2 * d.log()
        total += c * row
    # I(g)/s: symmetric log sum / (24*s), then -25*s/12.
    return total / ball(12 * mass) - ball(25 * mass / 12)


def leading_term(cert):
    return sum((ball(p.weight) * ball(p.coeff[0]).log() for p in cert.polys), arb(0))


def tail(cert, constant):
    beta = 2 * cert.mass + sum(p.weight * (len(p.coeff) - 1) for p in cert.polys)
    require(cert.right > beta, "tail derivative gate")
    margin = ball(cert.right - cert.target) + constant - ball(beta) * ball(cert.right).log()
    require(margin > 0, "tail margin")
    return {"beta_exact": str(beta), "margin": str(margin)}


def kernel(d):
    if d.is_zero():
        return arb(0), arb(0)
    log_d = abs(d).log()
    return d*d*(log_d/2 - arb(3)/4), d*(log_d - 1)


def at_point(cert, jumps, constant, x, target):
    value = ball(x - target) + constant
    for knot, jump in jumps:
        value -= 2 * ball(jump) * kernel(ball(x - knot))[0]
    for p in cert.polys:
        # Exact Horner avoids root approximations entirely for negative controls.
        qx = abs(eval_poly(p.coeff, x))
        require(qx > 0, "point is a polynomial root")
        value -= ball(p.weight) * ball(qx).log()
    return value


def add_series(coeffs, d, h, amplitude, is_log):
    """Add the Taylor polynomial and return an absolute geometric remainder."""
    ratio = -h / d
    length = abs(ratio)
    require(length < 1, "Taylor convergence")
    if is_log:
        coeffs[0] -= amplitude * abs(d).log()
        power = arb(1)
        for k in range(1, ORDER + 1):
            power *= ratio
            coeffs[k] += amplitude * power / k
        return abs(amplitude) * length**(ORDER+1) / ((ORDER+1) * (1-length))

    g, g1 = kernel(d)
    coeffs[0] += amplitude * g
    coeffs[1] += amplitude * g1 * h
    coeffs[2] += amplitude * abs(d).log() * h*h/2
    scale = -amplitude * d*d
    power = ratio*ratio
    for k in range(3, ORDER + 1):
        power *= ratio
        coeffs[k] += scale * power / (k*(k-1)*(k-2))
    return abs(scale) * length**(ORDER+1) / ((ORDER+1)*ORDER*(ORDER-1)*(1-length))


def quadratic_floor(coeffs):
    b0, b1, b2 = coeffs[:3]
    s = b1.abs_upper()
    q = b2.lower()
    if q > 0 and s < 2*q:
        return b0.lower() - s*s/(4*q)
    return b0.lower() + q - s


def cover(cert, jumps, constant):
    knots = [(x, -2 * ball(c)) for x, c in jumps]
    roots = [(lo, hi, hull(lo, hi), ball(p.weight))
             for p in cert.polys for lo, hi in p.roots]
    matrix = [[ball(Q(math.comb(j, i), 2**j))
               for j in range(i, ORDER+1)] for i in range(ORDER+1)]
    midpoint = cert.right / 2
    initial = [ball(midpoint - cert.target) + constant, ball(midpoint)]
    initial += [arb(0) for _ in range(ORDER-1)]
    tasks = [(midpoint, midpoint, initial, arb(0), knots, roots, 0)]
    cursor = Q(0)
    leaves = panels = deepest = 0
    minimum = critical = None
    coverage_sha = hashlib.sha256()
    while tasks:
        m, h, coeffs, error, knots, roots, level = tasks.pop()
        panels += 1
        bh = ball(h)
        near_knots, near_roots = [], []
        for x, a in knots:
            d = m - x
            if abs(d) > 5*h:
                error += add_series(coeffs, ball(d), bh, a, False)
            else:
                near_knots.append((x, a))
        for lo, hi, z, w in roots:
            if lo > m + 5*h or hi < m - 5*h:
                error += add_series(coeffs, ball(m) - z, bh, w, True)
            else:
                near_roots.append((lo, hi, z, w))

        # Avoid evaluating long lists of nearby sources on coarse panels.
        if len(near_knots) + len(near_roots) <= 64:
            b = coeffs[:3]
            uncertainty = error + sum((abs(c) for c in coeffs[3:]), arb(0))
            for x, a in near_knots:
                d = m-x
                bd = ball(d)
                if abs(d) > h:
                    g, g1 = kernel(bd)
                    b[0] += a*g
                    b[1] += a*g1*bh
                    b[2] += a*abs(bd).log()*bh*bh/2
                    uncertainty += abs(a)*bh**3 / ball(6*(abs(d)-h))
                else:
                    # v=(x-knot)/h has |v|<=2. The remainder
                    # h^2 v^2 log|v| / 2 lies in [-h^2/2, 3h^2/2].
                    scale = a*(bh.log()/2 - arb(3)/4)
                    b[0] += scale*bd*bd
                    b[1] += 2*scale*bd*bh
                    b[2] += scale*bh*bh
                    uncertainty += 3*abs(a)*bh*bh/2
            for lo, hi, z, w in near_roots:
                if hi < m-h or lo > m+h:
                    # -w log|x-r| is convex on this whole panel.
                    d = ball(m) - z
                    b[0] -= w*abs(d).log()
                    b[1] -= w*bh/d
                else:
                    max_distance = max(abs(m-h-hi), abs(m+h-lo))
                    b[0] -= w*ball(max_distance).log()
            bound = quadratic_floor(b) - uncertainty
            if bound > 0:
                left, right = m-h, m+h
                require(left == cursor, "gap or overlap in coverage")
                cursor = right
                leaves += 1
                deepest = max(deepest, level)
                lower = bound.lower()
                if minimum is None or lower < minimum:
                    minimum, critical = lower, (left, right)
                mantissa, exponent = lower.man_exp()
                coverage_sha.update(f"{left} {right} {mantissa} {exponent}\n".encode())
                continue

        require(h > FLOOR, f"inconclusive panel at {m}, radius {h}")
        for sign in (1, -1):
            child = [sum((coeffs[j] * matrix[i][j-i] * sign**(j-i)
                          for j in range(i, ORDER+1)), arb(0))
                     for i in range(ORDER+1)]
            tasks.append((m+sign*h/2, h/2, child, error, near_knots, near_roots, level+1))
    require(cursor == cert.right and panels == 2*leaves-1, "incomplete binary cover")
    return {"interval": ["0", str(cursor)], "leaves": leaves, "panels": panels,
            "deepest_bisection": deepest, "minimum_lower_margin": str(minimum),
            "critical_panel": list(map(str, critical)),
            "coverage_sha256_endpoints_and_dyadic_lower_margins": coverage_sha.hexdigest()}


def reject(fn, expected):
    try:
        fn()
    except ValueError as e:
        require(str(e) == expected, f"unexpected rejection: {e}")
        return str(e)
    raise ValueError(f"control should have failed: {expected}")


def controls(cert, tokens):
    mass = cert.masses[0]
    p = cert.polys[0]
    return {
        "trailing_data": reject(lambda: parse(tokens + ["junk"]), "trailing tokens"),
        "invalid_rational": reject(lambda: parse(tokens[:1] + ["1/0"] + tokens[2:]),
                                   "invalid rational"),
        "false_root_singleton": reject(
            lambda: validate(replace(cert, polys=(
                replace(p, roots=((Q(1, 2), Q(1, 2)),)), *cert.polys[1:]))),
            "false root bracket"),
        "nonpositive_polynomial_weight": reject(
            lambda: validate(replace(cert, polys=(replace(p, weight=-p.weight), *cert.polys[1:]))),
            "nonpositive polynomial weight"),
        "negative_hat_preserving_declared_sum": reject(
            lambda: validate(replace(cert, masses=(Q(-1), *cert.masses[1:]),
                                     mass=cert.mass-mass-1)), "negative hat mass"),
        "wrong_declared_sum": reject(lambda: validate(replace(cert, mass=cert.mass+1)),
                                     "declared mass mismatch"),
        "right_cutoff_below_beta": reject(lambda: tail(replace(cert, right=Q(1)), arb(0)),
                                          "tail derivative gate")
    }


def rounded_profile(token):
    """Reconstruct the original binary64 parse and 18-digit rounding exactly."""
    x = Q(token)
    if not x:
        return x
    mag = abs(x)
    e2 = mag.numerator.bit_length() - mag.denominator.bit_length()
    if mag < Q(2)**e2:
        e2 -= 1
    binary_step = Q(2)**max(e2-52, -1074)
    dyadic = round(mag/binary_step) * binary_step
    if not dyadic:
        return dyadic
    e10 = len(str(dyadic.numerator)) - len(str(dyadic.denominator))
    if dyadic < Q(10)**e10:
        e10 -= 1
    decimal_step = Q(10)**(e10-17)
    return (1 if x > 0 else -1) * round(dyadic/decimal_step) * decimal_step


def schema(candidate, parent, proposal):
    require(candidate.target == CANDIDATE and parent.target == CALIBRATION, "wrong targets")
    require(candidate.left == parent.left == Q(1, 100) and candidate.right == parent.right == 8,
            "wrong cutoffs")
    require(candidate.nodes == parent.nodes and len(candidate.nodes) == 8680, "different nodes")
    require(len(candidate.polys) == len(parent.polys) == 19, "wrong polynomial count")
    require(sum(len(p.roots) for p in candidate.polys) == 80, "wrong root total")
    for c, p in zip(candidate.polys, parent.polys):
        require(c.coeff == p.coeff, "different polynomial")
        for (cl, ch), (pl, ph) in zip(c.roots, p.roots):
            require(max(cl, pl) <= min(ch, ph), "root enclosures disagree")

    # The profile decimals represent a binary64 discovery output, rounded to
    # 18 significant digits before its exact 3/20 contribution is taken.
    data = json.loads(proposal.read_text(), parse_float=str, parse_int=str)
    counts = []
    for key, c, p in [
        ("weights", [t.weight for t in candidate.polys], [t.weight for t in parent.polys]),
        ("masses", candidate.masses, parent.masses)
    ]:
        proposed = data[key]
        require(len(proposed) == len(c) == len(p), f"{key} count")
        require(all(a == (17*b + 3*rounded_profile(v))/20
                    for a, b, v in zip(c, p, proposed)), f"{key} blend mismatch")
        counts.append(sum(a != b for a, b in zip(c, p)))
    return {"same_nodes": len(candidate.nodes), "same_polynomials": len(candidate.polys),
            "roots": 80, "changed_weights": counts[0], "changed_masses": counts[1],
            "mix_exact": "17/20 parent + 3/20 rationalized profile",
            "gain_vs_public": str(CANDIDATE-PUBLIC),
            "gain_vs_calibration": str(CANDIDATE-CALIBRATION)}


def tight_controls(candidate, parent):
    cj, pj = validate(candidate), validate(parent)
    ce, pe = energy(cj, candidate.mass), energy(pj, parent.mass)
    neighbor = Q(7196117799923919, 26843545600000000)
    tightened = Q("1.802224680640")
    midpoint = (Q(9211065529, 34359738368) + Q(4605532765, 17179869184))/2
    checks = [
        ("parent_neighbor_positive", parent, pj, pe, neighbor, CANDIDATE, True),
        ("parent_witness_negative", parent, pj, pe, WITNESS, CANDIDATE, False),
        ("candidate_unresolved_panel_midpoint_positive", candidate, cj, ce, midpoint,
         tightened, True),
        ("candidate_tighter_target_negative", candidate, cj, ce, midpoint+Q(1, 2**22),
         tightened, False)
    ]
    results = {}
    for name, cert, jumps, e, x, target, positive in checks:
        margin = at_point(cert, jumps, e, x, target)
        require(margin > 0 if positive else margin < 0, f"wrong point-control sign: {name}")
        results[name] = {"x_exact": str(x), "target_exact": str(target), "margin": str(margin)}
    return {"tight_point_controls": results}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=("schema", "candidate", "parent", "points"))
    parser.add_argument("--precision", type=int, default=192)
    args = parser.parse_args()
    ctx.prec = args.precision
    cp = FROZEN / "candidate.cert"
    pp, pj = FRESH / "final.cert", FRESH / "final.json"
    proposal = FROZEN / "reweight-proposal.json"
    inputs = {
        "candidate.cert": "7075eaff09e1dffc1d96aafeabf6b90ff65cb9513856b9499633877d1ddbb056",
        "final.cert": "39eab699e81d52a3d9f22e56d3c2b7bc8735167936091892395a92f4b96902a4",
        "final.json": "6954aa2d7db92fd129067d92159596890cba073b3ad69b9ee441fbfdc630f6b4",
        "reweight-proposal.json": "ee3626e17f36c8315c5f410485781b0e78b6cebc5c562c8488c150f8e1ca1604"
    }
    for path in (cp, pp, pj, proposal):
        require(digest(path) == inputs[path.name], f"hash mismatch: {path}")
    for path in (pp, pj):
        require(path.read_bytes() == (LIBRARY/"public"/path.name).read_bytes(),
                f"pinned public bytes differ: {path.name}")

    tokens = cp.read_text().split()
    candidate, parent = parse(tokens), load_parent(pp, pj)
    if args.mode == "schema":
        candidate_jumps, parent_jumps = validate(candidate), validate(parent)
        result = schema(candidate, parent, proposal)
        result["nonzero_jumps"] = [len(candidate_jumps), len(parent_jumps)]
        result["controls"] = controls(candidate, tokens)
    elif args.mode == "points":
        result = tight_controls(candidate, parent)
    else:
        cert = candidate if args.mode == "candidate" else parent
        jumps = validate(cert)
        e = energy(jumps, cert.mass)
        constant = e - leading_term(cert)
        result = {"target": str(cert.target), "mass_exact": str(cert.mass),
                  "nonzero_jumps": len(jumps), "energy_over_mass": str(e),
                  "leading_term": str(e-constant), "tail": tail(cert, constant)}
        witness = at_point(cert, jumps, e, WITNESS, CANDIDATE)
        raised = at_point(cert, jumps, e, WITNESS, CANDIDATE+Q(1, 10**9))
        require(raised < 0, "raised target not refuted")
        if args.mode == "parent":
            require(witness < 0 and witness + ball(CANDIDATE-CALIBRATION) > 0,
                    "parent point does not bracket its tight calibration")
        else:
            require(witness > 0, "candidate fails parent witness point")
        result["point_controls"] = {"x_exact": str(WITNESS),
                                    "margin_at_candidate_target": str(witness),
                                    "margin_at_1.802224681638": str(raised)}
        result["finite_cover"] = cover(cert, jumps, constant)
    print(json.dumps({"status": "PASS", "mode": args.mode, "prec_bits": ctx.prec,
                      "python_flint": flint.__version__, "inputs_sha256": inputs,
                      **result}, indent=2))


if __name__ == "__main__":
    main()
