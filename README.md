# The spectral edges of a driven Markov ring

**Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0 · 16 December 2026**

[Paper (PDF)](paper.pdf) · [TeX source](paper.tex) · [Reproduction program](verify.py) · [Recorded output](verification.txt) · [Citation](CITATION.cff)

### Frequencies at extremal relaxation rates

Which frequencies can accompany very fast or very slow relaxation?

Let a continuous-time Markov process jump both ways around an $n$-cycle. Fix the positive cycle affinity $F$ and write $r$ for the largest escape rate. A generator eigenvalue $-\Gamma+i\omega$ gives a decay rate $\Gamma$ and an angular frequency $\omega$. The normalized stochastic matrix $P=I+Q/r$ has at least one zero diagonal entry.

The paper determines the **entire vertical section** near either real endpoint of the spectrum of $P$. At each sufficiently small fixed distance $\delta>0$ from the endpoint, the attainable signed frequencies $\omega/r$ form the closed interval $[-Y(\delta),Y(\delta)]$. The boundary is real analytic and satisfies

$$
Y(\delta)=K\delta+cK(1+K^2)\delta^2+O(\delta^3).
$$

| Endpoint | Distance and dimension | Known slope $K$ | Quadratic factor $c$ |
| --- | --- | --- | --- |
| Fast, $-1$ | $\delta=2-\Gamma/r$, $n=2m+e\ge5$, $e\in\{0,1\}$ | $\tanh(F/(2m))\cot((2-e)\pi/(2m))$ | $1/2+e/m$ |
| Slow, $+1$ | $\delta=\Gamma/r$, $n\ge4$ | $\tanh(F/(2(n-1)))\cot(\pi/(n-1))$ | $1/(n-1)$ |

At the fast end all boundary points require equal escape rates. Equal escape rates also suffice for every interior ordinate. In even dimension the extremizers have period two in the directed probabilities. At the slow end the normalized extremizer is unique up to cyclic relabeling and orientation. Exactly one state has maximal escape rate and its two incident edges have equal stationary affinity increments. The distinction between different divisions of this affinity enters the frequency at third order.

The fast sections in dimensions 3 and 4 and the slow sections in dimension 3 are real near their respective endpoints. In the nontrivial dimensions the normalized tangent estimates are uniform over $0<F<\infty$ in the precise supremum sense of Theorem 1.2 and Corollary 8.2. The interval of analyticity may depend on $n$ and $F$.

### Original problem and scope

[Xu, Kolchinsky, Delvenne and Ito, Supplement (S3)](https://arxiv.org/abs/2507.08938v2) proposed an affine spectral region. The odd-ring counterexamples and the fixed-affinity endpoint question appear in [Parity of affine Karpelevich containment on Markov rings, §§7.2 and 8.2](https://doi.org/10.5281/zenodo.23919139). [Herz1](https://github.com/Herz1/markov-ring-endpoint-cones) found the two tangent cones and identified boundary curvature as a remaining question. [Zixuan He](https://doi.org/10.5281/zenodo.25035300) gave a feasibility test, explicit three-state sections and the sharp odd-ring slope at $-1$.

The new results concern exact local sections in higher dimensions, the second-order terms, the extremal rates and uniformity in affinity. The paper leaves the maximal continuation interval of the local formulae open.

**中文问题入口**　固定热力学亲和力和最大逃逸率，双向马尔可夫环在最快、最慢衰减附近能产生多高的振荡频率？本文给出谱区两端每条局部竖直截面的完整范围、二阶系数和达到边界的速率条件，并证明适当归一化后的切线估计在所有正亲和力上一致成立。

### Reproduction of the diagnostics

Use a clean Python 3.12 environment. Install the single dependency and run the standalone program.

```sh
python -m pip install mpmath==1.3.0
python -I -B -O verify.py
```

The program requires no network or data files at run time. The expected output is in [verification.txt](verification.txt). All tests use explicit failures, including under optimized Python.

- Exact rational checks cover 75 rows of the alternating-sign transformation and 96 two-edge eliminations. Negative controls change the closing sign, halve the holding term or omit the mass correction.
- At 125 decimal digits, 72 reconstructed positive rings cover $5\le n\le12$, $F=0.01,\log 3,40$ and three choices of the critical height. The program tests the original stochastic matrix, affinity, determinant, second-order coefficient and the even-dimensional identity. It prints a five-state example.
- At 95 digits, 18 families at two scales test every holding derivative. They include separate singletons and three-state clusters with unequal internal scales.
- At 75 digits, 108 slow rings cover $4\le n\le12$, $F=0.05,\log 3,40$ and four regular or singular divisions of the incident affinity. The compressed data are uniform. The tests compare the reduced equation with the original determinant and measure the third-order penalty of an unequal division while keeping those data fixed.

The analytic proofs establish the optimization, equality cases and uniform limits. The finite checks illustrate constructions and local identities. No formal proof assistant was used. The paper records the role of Astra, an AI assistant from OpenAI, in problem selection, derivation, verification and writing.

To build the paper, install XeLaTeX, Times New Roman and TeX Gyre Termes Math. Run `xelatex -no-shell-escape paper.tex` twice.

### Citation

Zirun Nie. *The spectral edges of a driven Markov ring*. Preprint, version 1.0, 16 December 2026. [Repository](https://github.com/GhoulRabbit/markov-ring-spectral-edges).
