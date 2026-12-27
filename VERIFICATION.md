# Dimension bounds for odd-length binary quantum codes of distance two

Version 2.0, 27 December 2026. Local mathematical review and reproducibility record.

## Scope

For a code of rank K put c = 1 − K/2^(n−2). The paper treats arbitrary binary subspaces with scalar compressions of all one-site errors. No additivity, purity, permutation symmetry or stabilizer hypothesis enters the finite or asymptotic upper bounds.

* At n = 9, 11, 13, 15, 17 and 19, the upper bounds are respectively 108, 444, 1815, 7379, 29879 and 120669. The last five use the integer separators of Section 9. Each argument excludes one rank and passes to larger ranks by restriction to a subspace.
* At odd n ≥ 101 the bound is nc ≥ 1/(3/5 + 12/n). The fourth inclusion–exclusion difference proves liminf nc > 5/3 along increasing odd lengths. The extra positive asymptotic gap is existential. The unrestricted order of the optimum deficit remains open.
* Under scalar action of a nonscalar product unitary, the exact optimum for all odd n ≥ 3 is the Smolin–Smith–Wehner dimension. The same conclusion holds for arbitrary complex product matrices with a nonzero eigenvalue on the entire code, at every odd n ≥ 3. Scalar action requires an eigenspace containing the entire code. Invariance of the code as a subspace is a weaker condition.

## Checks

Run in the directory containing the source files, with assertions enabled.

```
python check.py
python crosscheck.py
python certcheck.py
xelatex -interaction=nonstopmode -halt-on-error paper.tex
xelatex -interaction=nonstopmode -halt-on-error paper.tex
```

The proof of the general inequalities is analytic. The analytic exclusions in Section 7 are checked by check.py, using Python standard-library rational arithmetic and upper square roots computed from integer square roots. It also checks the numerical margins in the asymptotic argument and the exact fourth difference. The final four columns below are floors of one billion times the indicated rational quantities.

```
n | K_max <= | a_U | min(a'_j) | gamma | gap
9 | 108 | 15317087 | 34082970 | 5842407684 | 4130457
11 | 446 | 16056631 | 2760100 | 5330567371 | 1251317
13 | 1822 | 8000316 | 1553388 | 7225012781 | 438245
15 | 7400 | 1861534 | 1083697 | 9024045226 | 94160
17 | 29952 | 1292656 | 885328 | 10808276611 | 32050
19 | 120935 | 548066 | 707890 | 12682177574 | 6957
```

crosscheck.py is an additional numerical audit. It uses Python 3.10+ and NumPy (tested with NumPy 2.3.5). It rebuilds the affine inequality from the uncollected rows, solves the first moment and shadow equations together for the two dependent Pauli layers, eliminates the adjacent correlations, and compares all four columns to the rational test within 1.001 × 10^−9 after rescaling. The six independently recomputed gaps are 0.004130457210, 0.001251317685, 0.000438245056, 0.000094160541, 0.000032050140 and 0.000006957934.

The same script constructs full matrices of a five-qubit rank-six cycle-graph code, a rank-two code with one biased marginal and a rank-one code with five biased marginals. It checks the local projection identities, Pauli-layer identities, signed mixed terms, shadow test and row variances on these examples. It also checks the parity-sector counts and singular-value description for several nonnormal products. These are consistency checks. The mathematical proofs of the operator and asymptotic statements are in paper.tex.

## Independent integer certificates for Section 9

Run `python certcheck.py` from the release directory. The checker reads [certificates.json](certificates.json) and uses Python's standard library. Compare the entire output to [cert-results.txt](cert-results.txt). Each integer row gives n, K, L, U, the constant coefficient and the largest absolute residual coefficient. The final comparison includes the full worst-case residual bound 12·2ⁿ. The calculation uses no floating-point arithmetic. The common Bloch length lies in [L/10000, U/10000]. The program checks coverage through the first-moment cutoff. Restriction of a larger code to the excluded dimension preserves the compression constants.

| Length | Excluded rank | Successive endpoints in units of 1/10000 |
| ---: | ---: | --- |
| 11 | 445 | 0, 100, 200, 650 |
| 13 | 1816 | 0, 40, 80, 120, 200, 600 |
| 15 | 7380 | 0, 40, 90, 150, 520 |
| 17 | 29880 | 0, 50, 110, 445 |
| 19 | 120670 | 0, 45, 90, 440 |

Each record contains n, K, L, U and a dictionary of multipliers. The names `idem`, `ins`, `out` are the three fixed-weight equalities, and `KL` is the weight-one compression equality. The nonnegative rows are `u`, `flip`, `B`, the endpoint rows `low` and `sigma`, and the signed complement rows `R` followed by the spin bit and weight. The five-digit Gram keys follow Section 9. Each vector in a Gram entry contributes one outer product. A missing coefficient is zero.

### Optional numerical search

[find_cert.py](find_cert.py) contains the search and rounding routines. The search used Python 3.12, NumPy 2.3.5, SciPy 1.18.1 and Clarabel 0.11.1. It maximizes a normalized common margin, reconstructs Gram factors of the dual matrices and adjusts their coefficients in the null space of the equalities. The rows use either a QR correction or a regularized least-squares correction. The proof concerns the final integers. A different solver build may generate different factors or fail to find a separator.

```
python find_cert.py 11,445,2,0,100
python find_cert.py --all
```

The arguments are length, excluded rank, maximum kernel degree, lower endpoint and upper endpoint. The first command independently reproduced the first integer record exactly after JSON decoding. The second asks for all eighteen searches and can be slow. New files go into a separate recovered directory after checking. The stored records are sufficient to verify all eighteen exclusions without doing a search. This package does not include a Lean formalization.

## Details of the asymptotic equality test

The relation F ~ G in Section 5 means mean normalized squared Hilbert–Schmidt error o(c). The row means and positivity first give X'_i Q_ij ~ (X'_i)^2. Taking second and third weighted moments then gives (X'_i)^2 ~ X'_i/4. The domination 0 ≤ R_+ ≤ 4 E_i R_+ is used after multiplication on both sides by I − 4 E_i R_+ to pass this relation to R. The spectral rounding of 4λR gives a projection of normalized rank (25/16)c + o(c). For any fixed number of independent site labels, including possible repeated site draws, the normalized erasures of this projection have rank O(c 2^n). This rank bound allows a Hilbert–Schmidt error o(√c) to be traced against the code with error o(c). Averaged intersections propagate by applying one erasure at a time. The fourth inclusion–exclusion operator T satisfies T^2 ~ T, yet its mean trace on the code divided by c tends to −9/100. The contradiction excludes the limiting value 5/3.

## Nonorthogonal eigenbases

The rank comparison K > 2d/3 produces a single vector on one absolute level of the signed sum off each site. If a one-site marginal is diagonal, the singular vectors have equal amplitudes up to sign. Strict convexity of z artanh(z) then transfers the signed level of that vector to every vector of the code. A product unitary would fix the code. Otherwise every marginal has a nonzero off-diagonal entry. For distinct sites i and j with positive b_j, a flip at j on the vector chosen for i forces t_i = b_j. Thus all positive coefficients agree. One can omit a site so that an even number of them remain, contradicting the required level. The argument uses only fixed one-site marginals. Section 8 treats singular factors, Jordan blocks and the small lengths separately.

## Literature comparison

Searches on 27 December 2026 covered the original papers and preprints, aiXiv, Hexagon, web-indexed code tables, GitHub repository/README searches, and nearby authors' repositories. Searches included variants of "odd-length distance-two quantum", "nine-qubit 108 Xiang", "Smolin Smith Wehner parity eigenspace" and the leading constant. A direct issue search found Titov’s earlier general nine-qubit bound. I found no matching bound for the other five lengths, no matching strict asymptotic coefficient and no matching theorem for all odd product eigenspaces in the searches above.

* [Rains, Theorem 2](https://arxiv.org/abs/quant-ph/9704043) gives c ≥ 1/(n−1) in the odd-length regime.
* [Smolin, Smith and Wehner](https://arxiv.org/abs/quant-ph/0701065) give the construction of dimension 2^(n−2) − binom(n−1,(n−1)/2)/2. Its codewords lie in the +1 sector of the product of all X operators.
* [Xiang, Theorems 2, 3 and 6, Table 2 and Section 6](https://aixiv.online/pdf/2612.03867) gives the prior general finite row 109, 450, 1837, 7461, 30184 and 121815, and the pure bounds 108 and 446 at nine and eleven qubits. Section 6(i) asks whether a specific SDP approach reaches 108 at nine qubits. Here an analytic proof reaches that numerical target for arbitrary marginals. The question about that particular SDP remains separate. [Companion repository](https://github.com/xccElephant/odd-n-binary-quantum-codes).
* [Xiang, seven-qubit symmetries, v2](https://aixiv.online/abs/2612.07093) concerns local products preserving the code, at the hypothetical rank 25. The unrestricted seven-qubit optimum remains between 24 and 25. [Companion repository](https://github.com/xccElephant/a49-sos-barrier-symmetry).
* [Denis Titov, Physics Commons PC-90463](https://github.com/OpenRSI-Foundation/physics-commons/issues/4203), 20 December 2026, obtained 108 for arbitrary nine-qubit codes with a signed cubic inequality and a certificate involving 24 Gram matrices. Section 6 of this paper gets a signed estimate from a squared complement. The six analytic bounds use no semidefinite certificates.
* [Qian and Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/3922) proved equality of the one-site spectra above three quarters of the Singleton bound. Section 9 combines that result with Titov’s signed complement argument and higher-degree Gram kernels. For earlier semidefinite programming bounds see [Anglès Munné, Nemec and Huber](https://arxiv.org/abs/2408.10323) and [Anglès Munné and Huber](https://arxiv.org/abs/2603.19901).
* [Archived first version](https://github.com/GhoulRabbit/odd-distance-two-variance/tree/v1.0) gave an asymptotic coefficient of 13/9. This revision replaces the one-site estimate with a two-site variance test, a fourth-order equality obstruction, and the finite signed-correlation certificates.