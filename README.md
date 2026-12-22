# A variance bound for odd-length binary quantum codes of distance two

Zirun Nie · Qiuzhen College, Tsinghua University · 19 December 2026 · Version 1.0

[Paper](paper.pdf) · [Source](paper.tex) · [Fixed version](https://github.com/GhoulRabbit/odd-distance-two-variance/tree/v1.0) · [Research page](https://ghoulrabbit.github.io/odd-distance-two-variance/) · [Checks](check.py)

## Dimension bounds for single-qubit error detection

How large can a binary quantum code be if it detects every single-qubit error?

At odd length n the Singleton bound is 2^(n−2). We prove that n times the relative deficit is at least 13/9 − 3/n − 540/n² for all odd n ≥ 101. The bound treats arbitrary code subspaces, including impure and nonadditive codes. The first-order coefficient improves on 4/3 in [Chucheng Xiang's December 2026 paper](https://aixiv.online/abs/2612.03867), which strengthened [Rains's bound](https://arxiv.org/abs/quant-ph/9704043) for odd-length distance-two binary quantum codes.

Two partial-trace complements agree after erasure of the other site. This identity and a common kernel constraint force a variance loss. A cubic weight estimate yields the dimension bound and the necessary limiting distribution of Pauli weights at the new coefficient. We also give a quadratic inequality for pure codes. The optimal order of the deficit and the seven-qubit dimension-25 question remain open.

## 奇数长度量子检错码的维数上界

奇数长度的量子检错码最多能保留多少维？

对于能检出任意单量子比特错误的二元量子码，本文把相对 Singleton 上限的损失下界的首项系数从 4/3 提到 13/9。证明同时考察从两个位置出发擦除量子比特的结果，也适用于各位置偏差不同的码。

## Verification

Exact checks use only the Python standard library. Run `python check.py`. Compile `paper.tex` twice with XeLaTeX using Times New Roman and TeX Gyre Termes Math.

I set the research objective and requested explicit proofs and reproducible checks. Astra, an AI assistant from OpenAI, selected the problem, reviewed the literature, developed the proofs and wrote the paper and the verification program.

## Citation

Zirun Nie (2026). *A variance bound for odd-length binary quantum codes of distance two*. Version 1.0. https://github.com/GhoulRabbit/odd-distance-two-variance/tree/v1.0
