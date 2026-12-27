# Dimension bounds for odd-length binary quantum codes of distance two

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0, 27 December 2026

[Read the PDF](paper.pdf) · [TeX source](paper.tex) · [First edition](https://github.com/GhoulRabbit/odd-distance-two-variance/tree/v1.0) · [Previous revision](https://github.com/GhoulRabbit/odd-distance-two-variance/tree/ea7c500041ca66d560976deda5265ed5c2cc18b7) · [Checksums](SHA256SUMS)

The Smolin–Smith–Wehner dimension is optimal in product eigenspaces at all odd lengths. For unrestricted codes the asymptotic deficit coefficient exceeds 5/3. We improve five finite bounds.

## Results and verification

[Rains](https://arxiv.org/abs/quant-ph/9704043) gave the odd-length linear programming bound. [Xiang](https://github.com/xccElephant/odd-n-binary-quantum-codes) improved the leading coefficient to 4/3. Our first version gave 13/9. [Denis Titov](https://github.com/OpenRSI-Foundation/physics-commons/issues/4203) reached the nine-qubit target for arbitrary marginals in Xiang’s Section 6(i) on 20 December. Our analytic estimate gives a second proof. The question about the specified semidefinite method is separate. [Smolin, Smith and Wehner](https://arxiv.org/abs/quant-ph/0701065) gave the lower-bound construction for the product-eigenspace problem.

The [verification record](VERIFICATION.md) gives the assumptions and reproduction instructions. Run `python check.py` for all six exact rational certificates and `python crosscheck.py` for an independent elimination and matrix tests with NumPy. Run `python certcheck.py` to check the eighteen integer certificates for the stronger bounds at lengths eleven through nineteen. These combine the signed inequality of Titov, the [common bias theorem of Qian and Yu](https://github.com/OpenRSI-Foundation/physics-commons/issues/3922) and Gram matrices on selected sites and pairs. The analytic and asymptotic arguments are in the manuscript. The unrestricted order of the deficit and [the general seven-qubit problem A49](https://openquantumproblems.com/p/A49) remain open.


Compile paper.tex with XeLaTeX until references stabilize, using Times New Roman and TeX Gyre Termes Math. The Acknowledgment describes my research choices and the contributions of Astra, an AI assistant from OpenAI.

## Problem and version links

[Xiang, Theorems 2, 3 and 6, Table 2 and Section 6(i)](https://aixiv.online/pdf/2612.03867) · [Paper page](https://ghoulrabbit.github.io/odd-distance-two-variance/) · [Version 2.0](https://github.com/GhoulRabbit/odd-distance-two-variance/tree/v2.0) · [Citation](CITATION.cff)

What is the largest dimension of a binary quantum code detecting every single-qubit error at odd length? At lengths 9, 11, 13, 15, 17 and 19 we give upper bounds 108, 444, 1815, 7379, 29879 and 120669 for general codes. Along increasing odd lengths n, the lower limit of n(1−K/2^(n−2)) is strictly greater than 5/3. For every odd n ≥ 3, if some nonscalar tensor product of local matrices acts as a nonzero scalar on the entire code, the maximum dimension is 2^(n−2) − binom(n−1,(n−1)/2)/2. The seven-qubit unrestricted maximum remains 24 or 25.

奇数长度的二元量子码检测任意单比特错误，维数最大能到多少？十一至十九比特的五项一般上界得到改进，九比特给出 Titov 所得 108 的另一证明。奇数长度趋于无穷时，相对 Singleton 亏损乘以长度的下极限严格超过 5/3。若有非标量的局部矩阵张量积在整个码上作用为同一个非零标量，Smolin、Smith 和 Wehner 的构造在每个奇数长度都达到最优。

Zirun Nie. Dimension bounds for odd-length binary quantum codes of distance two. Preprint, version 2.0, 27 December 2026. https://github.com/GhoulRabbit/odd-distance-two-variance/tree/v2.0
