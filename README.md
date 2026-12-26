# Sharp exponential growth of uncentered maximal operators in high dimensions

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 26 December 2026

[Paper](paper.pdf) · [Source](paper.tex) · [Checksums](SHA256SUMS)

The exponential lower bound of Grafakos and Montgomery-Smith for uncentered Euclidean balls has the optimal base. The four radial limits in Question (1.27) of Ciccone and Wróbel all equal p/(p−1).

For the full operator norm we determine the exponential base. On radial inputs we also give the asymptotic constant for the Euclidean ball. The earlier [diameter-ball lower bound](https://arxiv.org/pdf/math/9412218) is sharp in both senses. We study all apertures for radial log-concave averages, including convergence to Gaussian averages at the critical scale.

## Verification

Compile paper.tex with XeLaTeX until the references stabilize. The fonts are Times New Roman and TeX Gyre Termes Math. The paper gives mathematical proofs. This version does not include a Lean formalization.

The [numerical checks](VERIFICATION.md) compare finite-dimensional kernels with the limiting expressions, test the leading factors and illustrate the dimension restriction for sphere measures. See the [recorded output](results.txt).

## Problem and version links

[Ciccone and Wróbel, Question (1.27), p. 8](https://arxiv.org/pdf/2607.06041#page=8) · [Paper page](https://ghoulrabbit.github.io/high-dimensional-uncentered-maximal-operators/) · [Version 1.0](https://github.com/GhoulRabbit/high-dimensional-uncentered-maximal-operators/tree/v1.0) · [Citation](CITATION.cff)

How fast does the uncentered Hardy–Littlewood maximal norm grow with dimension? Do the four centered norms on radial functions tend to one? For fixed 1 < p < ∞ and a = 1 − 1/p the exponential base is 2 sqrt(a^a / (1+a)^(1+a)). We determine the radial leading factor, the rates for radial log-concave probability densities at every aperture and the critical displacement scale. For Cartesian powers of symmetric convex bodies the base is a single-scale norm. At full aperture cubes have a strictly larger base than Euclidean balls.

非中心 Hardy–Littlewood 极大算子在欧氏球上的指数底数恰好达到 Grafakos 和 Montgomery-Smith 的下界。径向输入还得到首项常数。归一化径向对数凹核的无维数界恰好对应于位移至多为维数负二分之一次方量级。Ciccone 和 Wróbel 问题 (1.27) 的四个中心极限均为 p/(p−1)。

Zirun Nie. Sharp exponential growth of uncentered maximal operators in high dimensions. Preprint, version 1.0, 26 December 2026. https://github.com/GhoulRabbit/high-dimensional-uncentered-maximal-operators/tree/v1.0
