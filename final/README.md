# Schur–Siegel–Smyth trace lower bound 1.802224680654

Kairui Feng (SII & Tongji)

The exact rational certificate proves $C_{86}\ge901112340327/500000000000$.
The gain over LaVerdi's recorded bound is exactly $154/10^{12}$.
This version tightens the comparison threshold of the portfolio
construction in [stronger](../stronger/README.md) by $15/10^{12}$.
The nodes, integer auxiliary polynomials, rational hat masses and
auxiliary weights are byte-for-byte unchanged.

[Construction and analytic reduction](../stronger/PROOF.md) · [Independent audit](audit/verdict.md) · [Exact threshold scan](frozen/exact-ladder.jsonl)

The author-side exact replay closed all 16,410 terminal panels and the
analytic increasing right tail. The certificate retains the unrefereed
scope of the parent proof. OpenAI Codex assisted with the search, exact
checking and drafting. Kairui Feng (SII & Tongji) is responsible for
human verification.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 ../verify.py frozen/portfolio-final.cert --workers 4
~~~

The independent checker needs the two publicly archived parent files and
its fixed predecessor checkpoint. It verifies their hashes before replay.

~~~sh
mkdir -p audit/public
parent_url=https://raw.githubusercontent.com/alexanderlvdi/verified-results/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/27-smyth-trace-c86/cert
curl -fLsS "$parent_url/final.cert" -o audit/public/final.cert
curl -fLsS "$parent_url/final.json" -o audit/public/final.json
python3 audit/replay.py --frozen-dir frozen --prior ../stronger/candidate.cert --precision 192
~~~

The independent checker verified 17,371 exact terminal panels.
