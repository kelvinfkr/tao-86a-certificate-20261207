# Tao 86a independent audit

**PASS.** The frozen SSSH1 certificate proves
$C_{86}\ge 901112340327/500000000000 = 1.802224680654$.
The exact gains are $77/500000000000=0.000000000154$ over the public gate and
$3/200000000000=0.000000000015$ over the prior in-house bound.

## Public record and gate

Tao 86a asks for the liminf of trace divided by degree over distinct totally
positive algebraic integers. At `82efea5e49b05f002365c6fb2d52dd1a57e804ad`,
the lower-bound history and README table give Alexander LaVerdi's
$3604449361/2000000000=1.8022246805$ as the strongest listed lower bound,
with an asterisk. The problem page's introductory summary still gives the
older FireflySentinel value. The controller's dated SOTA JSON tracks
GameofSloanes, so the Tao history and table establish the public gate here.
[Problem and bound history](https://github.com/teorth/optimizationproblems/blob/82efea5e49b05f002365c6fb2d52dd1a57e804ad/constants/86a.md)
· [README table](https://github.com/teorth/optimizationproblems/blob/82efea5e49b05f002365c6fb2d52dd1a57e804ad/README.md#optimization-problems)

The numerical improvement clears the gate. Upstream asks for a dated and
cited history row, matching README table and Recent progress entries,
externally hosted reproducible evidence, and a Markdown-only contribution
with human review and AI disclosure. Asterisk removal requires qualifying
second-party evidence under the contribution rules.
[Contribution guidelines](https://github.com/teorth/optimizationproblems/blob/82efea5e49b05f002365c6fb2d52dd1a57e804ad/CONTRIBUTING.md)

The GitHub API scan at 14:14 UTC on 7 December 2026 found 16 open PRs at the
same main SHA. I checked all 32 complete changed-file patches and every PR
updated since 13:51 UTC. The two additions, #613 and #614, concern 3a and 3c.
The scan found zero changes to the 86a page or its README entry.
[Open PRs](https://github.com/teorth/optimizationproblems/pulls)
· [Saved scan](upstream/scan.json)

## Certificate and all-domain inequality

The certificate SHA-256 is
`4b0f3a918bc004673f6149823861ac3a0685df4ef8b911d71d7b11dc21d4f659`.
The frozen manifest, source JSON and ladder hashes match. Replacing the final
threshold token reproduces the earlier independently audited certificate
byte for byte, with SHA-256
`35a476e7d3a6e90b1f0c84d839e6ccc9bd288128bfe84b933d3ce9fc278eb1f4`.
I reused the earlier independent checker's arithmetic with the final digest
and threshold pinned. The replay consumes the entire SSSH1 stream and checks
8,680 strictly increasing rational nodes, 8,678 nonnegative rational hat
masses summing exactly to the positive declared mass, and 19 distinct
primitive integer polynomials with positive rational weights. Four exact root
singletons and 76 disjoint sign brackets exhaust the polynomial degrees, with
disjointness checked within each polynomial. The public comparator uses LaVerdi's
base certificate and five additions, both matched byte for byte to their
pinned archive and to the hashes in the Tao history row.
[SSSH1 specification](https://github.com/willk30/optimization-certificates/blob/ef957ba2ac41b4e8bc748e711f7b478d972b0166/c86-lower/PROOF.md)
· [LaVerdi archive](https://github.com/alexanderlvdi/verified-results/tree/fbfaaf3b7cd3bfb419db6e7885b531a00d528b8b/27-smyth-trace-c86)

Tomar's Lemma 2.1 takes finitely many nonzero integer polynomials, nonnegative
multipliers, and a compactly supported probability measure with bounded density.
For the continuous hat sum $g$ with mass $s>0$, take $\nu=g\,dx/s$ and the
energy multiplier $s$. The required inequality is

$$
F_T(x)=x-T-\sum_Q w_Q\log|Q(x)|-2U_g(x)+I(g)/s\ge0
$$

for every $x>0$ off the auxiliary roots. The replay checks the exact slope-jump
moments $0,0,2s$ and encloses the full self-energy from Lemma 2.3, including the
quartic correction. Lemma 2.1 uses integer resultants and discriminants and
the nonpositive logarithmic energy of the difference of two probability
measures. The limiting measure gives zero mass to the excluded roots.
[Tomar, Lemmas 2.1 and 2.3](https://hexagonmath.org/pdf/2611.00471v2#page=3)
