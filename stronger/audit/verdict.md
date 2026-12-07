# Tao 86a independent audit

**PASS.** The frozen portfolio certificate proves
$C_{86}\ge 1802224680639/1000000000000=1.802224680639$.
The exact gain is $139/10^{12}=0.000000000139$ over LaVerdi’s public table
entry and $1/10^{12}=0.000000000001$ over the previous in-house audit.

## Public baseline and contribution rules

Tao 86a asks for the liminf of trace divided by degree over distinct totally
positive algebraic integers. At
`82efea5e49b05f002365c6fb2d52dd1a57e804ad`, the lower-bound history and
README table both give LaVerdi’s $3604449361/2000000000=1.8022246805^*$.
The introductory summary on the problem page still cites the older
FireflySentinel value. The controller’s dated SOTA JSON covers GameofSloanes,
so I used Tao’s upstream history and README for this baseline.
[Problem and history](https://github.com/teorth/optimizationproblems/blob/82efea5e49b05f002365c6fb2d52dd1a57e804ad/constants/86a.md) ·
[README](https://github.com/teorth/optimizationproblems/blob/82efea5e49b05f002365c6fb2d52dd1a57e804ad/README.md)

The GitHub API scan found 14 open PRs at 2026-12-07 13:51:15 UTC.
I checked all 28 changed-file records and their complete patches. None changes
the 86a page or its README entry. A final check at 13:53:10 UTC confirmed the
same main SHA and open PR heads.
[Open PRs](https://github.com/teorth/optimizationproblems/pulls) ·
[Saved scan and PR heads](upstream/scan.json)

The contribution guidelines specify no minimum numerical increment.
They call for a dated, cited bound-history entry, matching README table
and recent-progress updates, externally hosted reproducible evidence,
Markdown-only changes, and human review with AI disclosure. Removing an
asterisk requires qualifying second-party evidence under the upstream rule.
[Contribution guidelines](https://github.com/teorth/optimizationproblems/blob/82efea5e49b05f002365c6fb2d52dd1a57e804ad/CONTRIBUTING.md)

## Certificate and implication

The portfolio SHA-256 is
`35a476e7d3a6e90b1f0c84d839e6ccc9bd288128bfe84b933d3ce9fc278eb1f4`.
I adapted the sibling audit’s independent checker after checking its
manifest. The replay parses the full SSSH1 stream and verifies 8,680
increasing rational nodes, 8,678 nonnegative rational hat masses whose
exact sum equals the positive declared mass, and 19 distinct primitive
integer polynomials with positive rational weights. Four exact root
singletons and 76 sign brackets exhaust the degrees. The portfolio retains
the public parent’s nodes and polynomials and reweights all 19 polynomial
multipliers and 6,067 hat masses. I fetched
the parent’s base certificate and five additions from the pinned public
archive and matched both hashes to Tao’s history row.
[SSSH1 specification](https://github.com/willk30/optimization-certificates/blob/ef957ba2ac41b4e8bc748e711f7b478d972b0166/c86-lower/PROOF.md) ·
[LaVerdi archive](https://github.com/alexanderlvdi/verified-results/tree/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/27-smyth-trace-c86) ·
[Replay JSON](replay.json)

Tomar’s Lemma 2.1 applies to a finite set of nonzero integer polynomials,
nonnegative multipliers and a compactly supported probability measure
with bounded density. For the nonnegative hat sum $g$ with mass $s>0$,
take $\nu=g\,dx/s$ and the energy multiplier $s$. The required inequality
holds if

$$
F_T(x)=x-T-\sum_Q w_Q\log|Q(x)|-2U_g(x)+I(g)/s\ge0
$$

for every $x>0$ off the auxiliary roots. Lemma 2.3 gives the slope-jump
kernels for $U_g$ and $I(g)$. The replay checks the exact slope-jump moments
$0,0,2s$ and encloses the full self-energy, including its quartic correction.
The lower-bound implication uses the integer resultants and discriminants
and the nonpositive logarithmic energy of the difference of two probability
measures. The limit argument gives zero mass to the excluded roots.
[Tomar, Lemmas 2.1 and 2.3](https://hexagonmath.org/pdf/2611.00471v2#page=3) ·
[Kirschenman, §§1–2](https://github.com/willk30/optimization-certificates/blob/ef957ba2ac41b4e8bc748e711f7b478d972b0166/c86-lower/PROOF.md)

The 192-bit Arb replay covers $(0,8]$ off the auxiliary roots, including the
interval below the declared left cutoff $1/100$. It uses dyadic panels,
order-24 Taylor enclosures with absolute remainder bounds, and local bounds
at roots and knots. For $x\ge8$, all roots and the nonnegative density lie
in $[0,8]$, giving $U_g(x)\le s\log x$ and
$\log|Q(x)|\le \log|\mathrm{lc}(Q)|+\deg(Q)\log x$. With exact
$B=2s+\sum_Q w_Q\deg(Q)<8$, the resulting lower bound has derivative
$1-B/x>0$. Its margin is checked at $8$.

The cover accepted 17,223 terminal panels after 34,445 panel checks. Its
smallest certified margin exceeds $1.62565\times10^{-15}$. The right-tail
margin exceeds $0.5356851553516$. The endpoint and lower-bound stream has
SHA-256 `69d3f5fde758b03d3a15759315553ab5e0122b05d8e3f5134908bc7a88e8a61e`.

At the prior audit’s exact point $x=7196118336794831/26843545600000000$,
the independent checker uses exact Horner evaluation followed by Arb
logarithms. The table shows rounded centers of the enclosures. Every
enclosure radius is below $5.2\times10^{-44}$.

| Certificate | Tested threshold | Margin at the point |
| --- | ---: | ---: |
| Portfolio | 1.802224680639 | $+1.68117736447\times10^{-11}$ |
| Portfolio | 1.802224681639 | $-9.83188226355\times10^{-10}$ |
| Unchanged LaVerdi | 1.8022246805 | $+1.37994662485\times10^{-10}$ |
| Unchanged LaVerdi | 1.802224680638 | $-5.33751539288\times10^{-15}$ |
| Unchanged LaVerdi | 1.802224680639 | $-1.00533751539\times10^{-12}$ |

The negative values refute the indicated certificate inequalities.
Seven planted failures were rejected, covering trailing data, a zero
denominator, a false root, a negative multiplier, a negative hat mass
with adjusted declared sum, a wrong declared sum and a cutoff below $B$.
The portfolio established the requested bound on the first replay. The
alternate’s SHA-256 was checked during the frozen manifest validation.
[Full Arb output and controls](replay.json)

## Replay

Run from the worktree root with Python 3.12 and `python-flint==0.9.0`.
The Python path below uses the sibling audit environment.

```sh
(cd frozen && shasum -a 256 -c SHA256SUMS)
(cd ../audit86/audit && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c audit/SHA256SUMS
../audit86/audit/.venv/bin/python -B audit/replay.py \
  --certificate frozen/portfolio.cert --precision 192
```

The live scan can be replayed with `python3 -B audit/scan_upstream.py`,
which refreshes the saved upstream snapshots.
