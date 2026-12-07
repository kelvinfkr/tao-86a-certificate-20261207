# Schur–Siegel–Smyth trace lower bound 1.802224680638

Kairui Feng (SII & Tongji)

The rational certificate proves C₈₆ ≥ 901112340319/500000000000 =
1.802224680638. It improves LaVerdi's listed 1.8022246805 by
1.38×10⁻¹⁰. The unchanged parent's scalar certificate passes
1.802224680637 and fails the new threshold at a specified rational point.
The new certificate keeps the parent nodes and polynomials, with
6,067 changed hat masses and all 19 auxiliary weights reweighted.

The result uses the resultant constraints and logarithmic-energy
argument of Tomar and Kirschenman's exact limiting reduction. The new
192-bit Arb replay certifies 17,203 terminal panels and the analytic
right tail. The result is unrefereed. OpenAI Codex assisted with finding
the reweight, checking both certificates, and drafting. Kairui Feng is
the human contributor responsible for verification.

[Construction and proof](PROOF.md) · [Independent candidate output](audit/replay-candidate.json)
· [Calibration and red controls](audit/replay-points.json)
· [Pinned public parent](https://github.com/alexanderlvdi/verified-results/tree/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/27-smyth-trace-c86)

## Reproduction

Use Python 3.12 and python-flint 0.9.0. The standalone certificate
replay uses only the new rational witness.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 verify.py candidate.cert --workers 4
~~~

The independently written audit can also compare the unchanged parent.
Place its two pinned files in parent and run the calls below. The
audit checks their fixed hashes.

~~~sh
mkdir -p parent
parent_url=https://raw.githubusercontent.com/alexanderlvdi/verified-results/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/27-smyth-trace-c86/cert
curl -fLsS "$parent_url/final.cert" -o parent/final.cert
curl -fLsS "$parent_url/final.json" -o parent/final.json
python3 audit/replay.py schema
python3 audit/replay.py candidate
python3 audit/replay.py parent
python3 audit/replay.py points --precision 256
~~~
