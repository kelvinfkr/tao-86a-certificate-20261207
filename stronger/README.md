# Schur–Siegel–Smyth trace lower bound 1.802224680639

Kairui Feng (SII & Tongji)

The exact rational certificate proves $C_{86}\ge 1802224680639/1000000000000$.
It improves LaVerdi's recorded bound by exactly $139/10^{12}$ and the earlier
rational reweight in this repository by $10^{-12}$.

A batched search nominated a direction adjusting rational hat masses and
auxiliary weights on LaVerdi's unchanged nodes and integer polynomials. Exact
Arb replay verified the finite domain and the analytic increasing right tail.
OpenAI Codex assisted with the search, reduction checks, and drafting.
Kairui Feng (SII & Tongji) is responsible for human verification.

The transcript `nomination.json` records the exact successful fallback and
the failed optimistic target. The new certificate is a distinct rational
construction. It retains the unrefereed analytic scope of the public parent.

[Proof](PROOF.md) · [Independent arithmetic output](audit/replay.json)

~~~sh
shasum -a 256 -c SHA256SUMS
python3 ../verify.py candidate.cert --workers 4
~~~

To repeat the independent checker, fetch the publicly archived parent files
into `audit/public/`. The script verifies both parent digests and the new
certificate digest before running.

~~~sh
mkdir -p audit/public
parent_url=https://raw.githubusercontent.com/alexanderlvdi/verified-results/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/27-smyth-trace-c86/cert
curl -fLsS "$parent_url/final.cert" -o audit/public/final.cert
curl -fLsS "$parent_url/final.json" -o audit/public/final.json
python3 audit/replay.py --certificate candidate.cert --precision 192
~~~

The independent replay verified 17,223 terminal panels. [Independent audit](audit/verdict.md)
