# Tao 86a rational reweight at 1.802224680638

The standalone certificate proves that the Schur–Siegel–Smyth trace constant
is at least `901112340319/500000000000 = 1.802224680638`. This exceeds
LaVerdi's published endpoint by exactly `69/500000000000` and the verified
unchanged-parent calibration by `1/1000000000000`.

The certificate retains the parent's rational knots and its 19 integer
polynomials, with all 80 real roots isolated. Each hat mass and polynomial
weight is the exact convex combination of `17/20` of the public value and
`3/20` of a numerically selected profile, rounded at 18 significant digits
before rationalization. The hash-bound proposal is included for independent
reconstruction. The exact check validates the roots, weights, density
moments and cutoff rather than trusting the numerical screening.

The limiting argument combines the integer resultant constraints and
logarithmic-energy inequality in Tomar's lemma. The finite computation
proves the strict scalar inequality for every positive real input, using
192-bit Arb to cover the finite interval and the increasing analytic
right-tail bound. This is the same unrefereed analytic reduction used by
the public parent. The arithmetic verification only concerns this
specified rational construction.

[Public Tao 86a page](https://github.com/teorth/optimizationproblems/blob/82efea5e49b05f002365c6fb2d52dd1a57e804ad/constants/86a.md)
· [Public LaVerdi parent](https://github.com/alexanderlvdi/verified-results/tree/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/27-smyth-trace-c86)
· [Tomar](https://hexagonmath.org/pdf/2611.00471v2#page=3)
· [Kirschenman's proof](https://github.com/willk30/optimization-certificates/blob/ef957ba2ac41b4e8bc748e711f7b478d972b0166/c86-lower/PROOF.md)

```sh
shasum -a 256 -c SHA256SUMS
python3 verify.py candidate.cert --workers 4
```

The fixed primary replay returns 16,228 terminal intervals. The minimum
reported lower margin exceeds `5.0849×10⁻¹⁴`. The analytic tail margin
exceeds 0.5356851552. [Raw exact replay](candidate-replay.json)
