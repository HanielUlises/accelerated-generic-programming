---
slug: analysis-and-implementation-of-the-nine-fourths-bound
title: "Analysis and Implementation of the 9/4 Bound: A Better Exponent, Not a Faster Kernel"
authors: [hpc]
tags: [numerical-analysis, constexpr, performance, hpc]
date: 2026-12-21T18:00:00
---

In October 2026 OpenAI posted a proof that two $n \times n$ matrices can be multiplied with
$O(n^{9/4+\varepsilon})$ arithmetic operations. This note implements and verifies the finite
identity at the start of the proof, estimates the size of the explicit algorithm that follows from
it, and measures the fast algorithms that can be run. In short: the exponent is a theorem about the
limit, the algorithm that attains it could not be stored in the observable universe, and on one
core Strassen's 1969 algorithm is still the one that saves time.

<!-- truncate -->

## The claim

The exponent of matrix multiplication over a field $F$ is the infimum $\omega_F$ of the reals
$\tau$ such that two $n \times n$ matrices over $F$ can be multiplied with $O(n^{\tau})$
operations in $F$. Classical multiplication gives $\omega \le 3$, and $\omega \ge 2$ because every
entry of the result must be written. Strassen's seven-product identity gave $\omega \le \log_2 7
\approx 2.807$ in 1969. From 1990 onward the improvements came from the Coppersmith–Winograd tensor
and refinements of the laser method. The last of them reached $\omega < 2.371177$ (Dupont et al.,
August 2026) and $\omega < 2.37115924$ (Zadeh, October 2026).

The OpenAI preprints are in the repository `openai/math`, whose README describes them as the output
of an unreleased internal model. Three concern this problem:

- *Complex Matrix Multiplication Below 2.258 and Rectangular Bounds*, 24 September 2026:
  $\omega < 2.258$ over every field of characteristic zero.
- *An Upper Bound of 9/4 for the Matrix Multiplication Exponent*, 2 October 2026:
  $\omega_{\mathbb{C}} \le 9/4$.
- *The matrix multiplication exponent is nine fourths*, 24 November 2026: $\omega_F = 9/4$ for
  every field. For every $n \ge 2$, a formal arithmetic circuit for the $n \times n$ product needs
  at least $\lceil n^{9/4}/2 \rceil$ multiplication or division gates, and a bilinear algorithm at
  least $\lceil n^{9/4} \rceil$ products.

The upper bound has been re-derived independently. Amanov, van den Berg and Zuiddam extend it to
every field. Doğan, Lysikov, Sakabe and Walter avoid spectral points. Li recasts the central step as
an untwisting lemma for semidirect sums of tensors. Pass gives a constructive proof, used below. The
lower bound is a separate and longer argument. OpenAI states that its Lean development proves the
exponent $9/4$ for division-free programs. I found no independent check of the lower bound.

Even if the lower bound holds, it constrains nothing at practical sizes. For $4 \times 4$ it asks
for at least $\lceil 4^{9/4} \rceil = 23$ products, and the best known count over the rationals is
48.

## Exponent and time

An exponent bound says that for every $\tau > \omega$ there are constants $C_\tau$ and $n_\tau$
with cost at most $C_\tau n^{\tau}$ for $n \ge n_\tau$. It says nothing about either constant. All
the bounds below Strassen's rest on the same mechanism. A fixed identity multiplies $v \times v$
block matrices with $r$ block products, and recursion on it costs $O(n^{\log_v r})$. The exponent
depends only on the ratio of logarithms. The constant depends on $v$, which must be reached before
the first level of recursion applies, and on the additions the identity needs. For Strassen,
$v = 2$ and $r = 7$. For the laser-method bounds $v$ has never been written down, and nobody
implements them.

## The construction

The October proof is non-constructive. It establishes inequalities for every point of Strassen's
asymptotic spectrum and concludes the bound by duality. No algorithm is exhibited.

Pass makes the argument explicit, and the explicit version shows where the size comes from.

<figure>

![From the shifted tripling to the exponent bound: packing, many variables, a block identity, recursion](./figures/nine-fourths-chain.svg)

<figcaption>Figure 1. The explicit construction of Pass. Only the first step has a size at which it can be run and inspected.</figcaption>
</figure>

1. A finite identity computes three polynomial products from one, modulo a formal parameter
   $\varepsilon$.
2. A telescoping generalisation computes $c + 2$ products from $c$, with longer inputs.
3. Applying it in $2d$ separate variables multiplies the gain: $(c+2)^{2d}$ products from
   $c^{2d}$.
4. Three role-exchanged copies, tensored, reduce all three matrix dimensions at once and give a
   fixed $v \times v$ identity with $r$ block products.
5. Recursion on that identity gives an $O(n^{\log_v r})$ algorithm in integer arithmetic.

For fixed $c$, enough variables and rounds bring $\log_v r$ arbitrarily close to

$$
\frac{3}{2} \cdot \frac{\log\bigl(1 + 3/(c - 1)\bigr)}{\log\bigl(1 + 2/c\bigr)},
$$

which is $2.367$ for $c = 10$, $2.261$ for $c = 100$, and tends to $9/4$.

## The finite identity

The first step is Lemma 4.2 of the October preprint, called shifted tripling there and stated as a
degeneration of tensors. Read as a computation, it concerns polynomials. Let $A$ have length $a$
(degree below $a$), let $P_1, P_2$ have length $h$, and let $Q$ have length $h + a - 1$. Form

$$
Y = P_1 + \varepsilon z^{h} Q + z^{2h+a-1} P_2, \qquad Z = A\,Y.
$$

$Y$ has length $3h + a - 1$, so $Z$ is one polynomial product. Its coefficients fall into three
ranges.

<figure>

![Coefficient positions of Y and of Z = AY in the shifted tripling with a = 3 and h = 4](./figures/shifted-tripling.svg)

<figcaption>Figure 2. The case a = 3, h = 4. The middle range of Z receives nothing from P₁ or P₂, only ε times coefficients of AQ. The other coefficients of εAQ overlap the two outer products.</figcaption>
</figure>

The product $A P_1$ ends at position $h + a - 2$, and $z^{2h+a-1} A P_2$ starts at $2h + a - 1$.
The $h$ positions between them contain only $\varepsilon$ times the coefficients $a - 1, \dots,
a + h - 2$ of $AQ$, those that involve every coefficient of $A$. This is the middle product, and
division by $\varepsilon$ recovers it exactly. The outer ranges give $A P_1$ and $A P_2$ plus
$\varepsilon$ times other coefficients of $AQ$, so they are correct modulo $\varepsilon$.

```cpp
std::vector<T> Y(3 * h + a - 1, T{});
for (std::size_t j = 0; j < h; ++j) Y[j] = P1[j];
for (std::size_t j = 0; j < h + a - 1; ++j) Y[h + j] += eps * Q[j];
for (std::size_t j = 0; j < h; ++j) Y[2 * h + a - 1 + j] = P2[j];

const std::vector<T> Z = mul(A, std::span<const T>(Y));

TriplingResult<T> r;
r.full1.assign(Z.begin(), Z.begin() + static_cast<std::ptrdiff_t>(h + a - 1));
for (std::size_t t = 0; t < h; ++t) r.mid.push_back(inv_eps * Z[h + a - 1 + t]);
r.full2.assign(Z.begin() + static_cast<std::ptrdiff_t>(2 * h + a - 1), Z.end());
return r;
```

The saving is in bilinear rank. A product of lengths $a$ and $b$ needs $a + b - 1$ multiplications
of input-dependent values by evaluation and interpolation, and no fewer. The middle product has the
same rank as the full product of the same lengths. Hence:

| Method | Products of input-dependent values | $a = h = L$ |
| --- | --- | --- |
| Three separate products | $3(a + h - 1)$ | $6L - 3$ |
| Shifted tripling, modulo $\varepsilon$ | $3h + 2a - 2$ | $5L - 2$ |
| Shifted tripling, exact | $2(3h + 2a - 2)$ | $10L - 4$ |

The last row removes $\varepsilon$ by Bini's interpolation. Every output is affine in
$\varepsilon$, so runs at $\varepsilon = 1$ and $\varepsilon = -1$ average to the exact result. At
one level this doubles the cost and the saving becomes a loss. After $k$-fold tensoring the degree
in $\varepsilon$ grows linearly in $k$, so removing it costs a factor polynomial in $k$, while the
gain is raised to the power $k$. The exponent sees only the gain.

## From three to c + 2

Pass generalises the identity by telescoping. Take right inputs $P_1, \dots, P_{c+1}$ of length $b$
and a shift $t$ with $ct \ge a + 2b - 1$. Split $Q$ into blocks $Q^{(j)}$ of $t$ coefficients and
form

$$
E_j = P_j - z^{t} P_{j+1} + \varepsilon z^{b} Q^{(j)}, \qquad 1 \le j \le c.
$$

Then

$$
\sum_{j=1}^{c} z^{t(j-1)} A E_j = A P_1 + \varepsilon z^{b} A \tilde Q - z^{ct} A P_{c+1},
$$

where $\tilde Q$ is $Q$ shifted to start at the first block. The intermediate products cancel. The
two that remain leave a gap of $b$ coefficients, which the middle product of $A$ and $Q$ fills, as
in Figure 2. The $c$ products $A E_j$ have right inputs of length $b + t$ and yield $c + 1$ full
products and one middle product. For $c = 1$ this is the shifted tripling.

The gain per step is $(c+2)/c$ in the number of outputs. It is paid for by the longer inputs, a
factor of about $1 + 3/(c-1)$ in length when the step is repeated. Both enter the exponent above,
the gain in the denominator and the length in the numerator.

## How large is the identity

Theorem 4.3 of Pass's paper fixes the parameters. It takes $u = c^{2d}$ sources, keeps
$w \ge (c+2)^{2d}/(d+1)$ targets of a common shape, sets $\Lambda = \lfloor w/u \rfloor^{2}$, and
requires

$$
64\,\rho^{6d} < \Lambda^{\tau}, \qquad \rho = 1 + \frac{3}{c - 1}.
$$

After $k$ rounds the identity has side $v_k = w^{2} \Lambda^{k}$ and costs at most
$64^{k} w^{9} (2L_k - 1)^{6d}$ multiplications, where $L_k$ grows like $\rho^{k}$. The exponent
$\tau$ is reached once this is below $v_k^{\tau}$.

I evaluated these conditions numerically and minimised $v_k$ over $c$, $d$ and $k$. The estimate
ignores the floors and the further enlargement from removing $\varepsilon$, so it errs on the small
side:

| Target exponent $\tau$ | $\log_{10} v$ | $c$ | $d$ | $k$ |
| --- | --- | --- | --- | --- |
| $2.807$ (Strassen's) | $9.2 \times 10^{3}$ | 6 | 131 | 143 |
| $2.6$ | $4.7 \times 10^{4}$ | 9 | 354 | 386 |
| $2.4$ | $9.1 \times 10^{5}$ | 20 | 2,159 | 2,572 |

Merely to match Strassen's exponent, the identity multiplies matrices whose side has about 9,000
decimal digits. The observable universe holds about $10^{80}$ atoms. These are sufficient
conditions from one proof, and a sharper analysis would reduce them, but not by thousands of orders
of magnitude without a different idea. Pass calls the algorithm galactic, and the figures support
the word.

## Verification

A computation modulo a formal parameter can be checked exactly. The test instantiates the identity
with scalars in $\mathbb{Z}[\varepsilon, \varepsilon^{-1}]$, evaluates it on every pair of basis
inputs, and requires each output to have the target as its constant term and no negative power of
$\varepsilon$. The check runs during compilation:

```cpp
static_assert(tripling_violations(1, 1) == 0);
static_assert(tripling_violations(2, 1) == 0);
static_assert(tripling_violations(2, 4) == 0);
static_assert(tripling_violations(3, 2) == 0);
static_assert(tripling_violations(4, 3) == 0);
```

At run time the exact form is compared with direct products for $a \in \{1, 2, 3, 5, 8\}$ and
$h \in \{1, 2, 4, 7\}$. With a numeric $\varepsilon$ the error falls in proportion to
$\varepsilon$. With rational interpolation as the multiplier, the case $a = 4$, $h = 3$ performs 15
products of input-dependent values where three separate products need 18.

The matrix schemes are checked the same way. A scheme with $R$ products for the $M \times K$ by
$K \times N$ product is correct over every ring exactly when the Brent equations hold:

$$
\sum_{r=1}^{R} U_{r,ij}\, V_{r,j'k}\, W_{r,i'k'} = \delta_{jj'}\,\delta_{ii'}\,\delta_{kk'}.
$$

For a $4 \times 4$ scheme these are $16^{3} = 4096$ equations, evaluated in integer arithmetic after
clearing denominators:

```cpp
static_assert(brent_violations(schemes::classical<2, 3, 4>()) == 0);
static_assert(brent_violations(schemes::strassen) == 0);
static_assert(brent_violations(schemes::winograd) == 0);
static_assert(brent_violations(schemes::dps48) == 0);
```

A copy of either scheme with one coefficient altered fails the check, so the check is not vacuous.

## What can be run

None of the algorithms in this section is due to OpenAI. They are the explicit bilinear algorithms
with the fewest products at small sizes that are usable over the reals:

- Strassen's seven products for $2 \times 2$, and Winograd's variant with 15 block additions
  instead of 18.
- A $4 \times 4$ scheme with 48 products and rational coefficients, by Dumas, Pernet and
  Sedoglavic. Two levels of Strassen use 49. The count 48 was first reached by AlphaEvolve in May
  2025 with complex coefficients, and Dumas, Pernet and Sedoglavic obtained a rational version.
  AlphaTensor's 47 products of 2022 hold only in characteristic two.

The coefficients of the rank-48 scheme come from the catalogue of fast matrix multiplication
algorithms at the University of Lille, converted by a script and verified by the Brent check. A
recursive driver applies any scheme until a dimension falls to a cutoff, then calls a kernel, and
zero-pads dimensions that are not multiples of the block shape. The tests compare every algorithm
with the classical product on square, rectangular and odd shapes, exactly, with small integers in
`double` and in rational arithmetic, also under AddressSanitizer and UBSan.

Two controls run the classical algorithm through the same driver, with 8 products for $2 \times 2$
blocks (`rec8`) and 64 for $4 \times 4$ blocks (`rec64`). Copying blocks into contiguous storage
alone speeds up a simple kernel, and the controls separate that effect from the effect of having
fewer products.

## Operations

Counts were measured by running each algorithm on a scalar type that counts its own operations, for
$n = 256$ with cutoff 16:

| Algorithm | Multiplications | Additions | Scalings by a constant |
| --- | --- | --- | --- |
| Classical | 16,777,216 | 16,711,680 | 0 |
| Strassen | 9,834,496 | 12,514,560 | 0 |
| Strassen–Winograd, scheduled | 9,834,496 | 11,965,440 | 0 |
| Rank 48 | 9,437,184 | 24,576,000 | 5,505,024 |

The rank-48 scheme has the fewest multiplications and twice the additions of Strassen. Evaluated
naively, its linear combinations cost 960 block additions per level, against 18 for Strassen. Its
authors give a straight-line program with far fewer operations, which is not used here.

## Time

Seconds on one core, with the blocked kernel below a cutoff of 64:

| Algorithm | Products per level | $n = 1024$ | $n = 2048$ |
| --- | --- | --- | --- |
| Blocked, no recursion | | 0.295 | 2.33* |
| `rec8` | 8 | 0.226 | 1.81 |
| Strassen | 7 | 0.153 | 1.10* |
| Strassen–Winograd | 7 | 0.148 | 1.08* |
| `rec64` | 64 | 0.213 | 1.93 |
| Rank 48 | 48 | 0.218 | 1.97* |
| ATLAS `dgemm` | | 0.155* | 1.24 |

<figure>

![Seconds for n = 2048 on one core for seven algorithms](./figures/matmul-timings.svg)

<figcaption>Figure 3. The n = 2048 column of the table. Shaded bars use fewer products than classical multiplication.</figcaption>
</figure>

At $n = 2048$ Strassen's recursion has five levels, and the multiplication count falls to
$(7/8)^{5} = 0.51$ of the control's. The time falls to $0.61$ of it. The rank-48 scheme has three
levels and $(48/64)^{3} = 0.42$ of the control's multiplications, and takes $1.02$ times as long.
Its additions consume the whole saving.

The ratio to the control depends on the size, because each level adds copying and additions that
pay off only when the products they save are large enough.

<figure>

![Time of Strassen, Winograd and the rank-48 scheme relative to their classical controls, against n](./figures/matmul-ratio.svg)

<figcaption>Figure 4. Time divided by the time of the control with the same block shape, cutoff 64. Below the line the scheme is faster. The values for n = 2048 come from the separate runs in the table above.</figcaption>
</figure>

Strassen breaks even at $n = 128$, with a single level, and gains from there. Winograd's variant
loses at small sizes and catches up at $n = 512$. The rank-48 scheme loses at every size measured.
At $n = 128$ its single level performs 960 additions on $32 \times 32$ blocks to save 16 of 64
products, and takes 65 per cent longer than the control.

The cutoff sets the number of levels. At $n = 1024$:

| Cutoff | Levels | `rec8` (s) | Strassen (s) | Winograd (s) |
| --- | --- | --- | --- | --- |
| 16 | 6 | 0.446 | 0.235 | 0.187 |
| 32 | 5 | 0.269 | 0.176 | 0.147 |
| 64 | 4 | 0.220 | 0.143 | 0.147 |
| 128 | 3 | 0.279 | 0.154 | 0.164 |
| 256 | 2 | 0.231 | 0.226 | 0.207 |

The fastest configurations stop between 32 and 128, where the blocks fit in the L1 and L2 caches.
Deeper recursion saves products that already cost less than the additions around them.

With the ATLAS `dgemm` below a cutoff of 128, at $n = 2048$, Strassen–Winograd took 0.93 s*,
Strassen 1.02 s and the rank-48 scheme 1.29 s, against 1.24 s for `dgemm` alone. Against a tuned
library the margins would differ, and they were not measured.

<small>Intel Core i7-10870H (8 cores, AVX2 and FMA; 32 KiB L1d and 256 KiB L2 per core, 16 MiB
shared L3). One thread pinned to one core, `powersave` governor with turbo active. GCC 14.3.0,
`-std=c++23 -O3 -march=native`. Minimum of three to five repetitions after one warm-up, then the
minimum over two or three separate runs, with other load on the machine. Entries marked * varied by
more than 10 per cent between runs. The only BLAS installed was the generic Ubuntu build of ATLAS
3.10.3, serial, at about 13 GFLOP/s.</small>

## Accuracy

The fast algorithms are less accurate. Each level forms linear combinations whose rounding errors
are amplified by the products that follow, and their error bounds hold in norm rather than entry by
entry. Maximum entrywise error at $n = 1024$ against a `long double` reference, inputs uniform in
$[-1, 1]$:

| Cutoff | Levels | `rec8` | Strassen | Winograd |
| --- | --- | --- | --- | --- |
| 256 | 2 | $4.2 \times 10^{-14}$ | $2.1 \times 10^{-13}$ | $4.2 \times 10^{-13}$ |
| 128 | 3 | $2.6 \times 10^{-14}$ | $3.2 \times 10^{-13}$ | $6.7 \times 10^{-13}$ |
| 64 | 4 | $1.8 \times 10^{-14}$ | $4.7 \times 10^{-13}$ | $1.3 \times 10^{-12}$ |
| 32 | 5 | $1.5 \times 10^{-14}$ | $9.6 \times 10^{-13}$ | $2.6 \times 10^{-12}$ |
| 16 | 6 | $1.3 \times 10^{-14}$ | $1.4 \times 10^{-12}$ | $6.2 \times 10^{-12}$ |

The classical control becomes more accurate with depth, since it sums shorter runs. The fast
algorithms lose a factor of 1.5 to 2.4 per level. At cutoff 64 the rank-48 scheme reached
$3.1 \times 10^{-13}$, ATLAS $4.4 \times 10^{-14}$ and the plain triple loop $1.3 \times 10^{-13}$.
Winograd's variant saves three additions per level and is the least accurate, a known trade-off.

## Conclusions

- The 9/4 bound is a statement about the limit. Its explicit form improves on nothing until the
  side of the matrices has thousands of digits, and it will not be implemented.
- Its first step is a small, exact identity. It is implemented here, and the compiler checks it.
- On one core the measured gain comes from Strassen's identity: about 40 per cent at $n = 2048$.
  At $n = 1024$ its error is about 25 times that of the classical control.
- Fewer multiplications do not mean less time. The rank-48 scheme needs 25 per cent fewer
  multiplications than two levels of classical blocking and is slower at every size measured,
  because of its additions.

## Code

The implementation consists of three headers, a test file, a benchmark, and the script that
converts the catalogue's rank-48 coefficients. The tests pass with GCC 14.3, GCC 15 and Clang 18.
The code is on the [`main` branch](https://github.com/HanielUlises/accelerated-generic-computation/tree/main/fast-matmul)
of this site's repository, with the raw measurements in `results/`.

## References

- OpenAI, *An Upper Bound of 9/4 for the Matrix Multiplication Exponent*, 2 October 2026,
  [github.com/openai/math](https://github.com/openai/math/blob/main/preprints/Matrix-Multiplication-Nine-Fourths-October-2-2026/paper.pdf).
- OpenAI, *Complex Matrix Multiplication Below 2.258 and Rectangular Bounds*, 24 September 2026,
  [github.com/openai/math](https://github.com/openai/math).
- OpenAI, *The matrix multiplication exponent is nine fourths*, 24 November 2026,
  [github.com/openai/math](https://github.com/openai/math/blob/main/preprints/The-matrix-multiplication-exponent-is-nine-fourths-November-24-2026/paper.pdf).
- R. Pass, *Matrix Multiplication from Polynomial Packings: A Constructive Proof of ω ≤ 9/4*,
  [arXiv:2610.28627](https://arxiv.org/abs/2610.28627), 2026.
- A. Amanov, M. van den Berg and J. Zuiddam, *Multiplying matrices via polynomials: exposition and
  barriers*, [arXiv:2610.30054](https://arxiv.org/abs/2610.30054), 2026.
- M. L. Doğan, V. Lysikov, K. Sakabe and M. Walter, *Tensor value and the 9/4 bound for matrix
  multiplication*, [arXiv:2611.09716](https://arxiv.org/abs/2611.09716), 2026.
- B. Li, *Semidirect sums of tensors and the matrix multiplication exponent*,
  [arXiv:2611.04175](https://arxiv.org/abs/2611.04175), 2026.
- E. Dupont et al., *Improving the matrix multiplication exponent with modern optimization and
  AlphaEvolve*, [arXiv:2608.16884](https://arxiv.org/abs/2608.16884), 2026.
- R. Zadeh, *A faster matrix multiplication algorithm through structured optimization*,
  [arXiv:2610.10593](https://arxiv.org/abs/2610.10593), 2026.
- J.-G. Dumas, C. Pernet and A. Sedoglavic, *A non-commutative algorithm for multiplying 4×4
  matrices using 48 non-complex multiplications*, [arXiv:2506.13242](https://arxiv.org/abs/2506.13242),
  2025. Coefficients from [fmm.univ-lille.fr/4x4x4.html](https://fmm.univ-lille.fr/4x4x4.html).
- J.-G. Dumas et al., *A more accurate rational non-commutative algorithm for multiplying 4x4
  matrices using 48 multiplications*, [arXiv:2603.18699](https://arxiv.org/abs/2603.18699), 2026.
- A. Novikov et al., *AlphaEvolve: A coding agent for scientific and algorithmic discovery*,
  [arXiv:2506.13131](https://arxiv.org/abs/2506.13131), 2025.
- A. Fawzi et al., *Discovering faster matrix multiplication algorithms with reinforcement
  learning*, Nature 610, 2022.
- S. Winograd, *On Multiplication of 2 × 2 Matrices*, Linear Algebra and its Applications 4, 1971.
- V. Strassen, *Gaussian elimination is not optimal*, Numerische Mathematik 13, 1969.
- D. Bini, *Relations between exact and approximate bilinear algorithms. Applications*, Calcolo 17,
  1980.
- B. Boyer, J.-G. Dumas, C. Pernet and W. Zhou, *Memory efficient scheduling of
  Strassen–Winograd's matrix multiplication algorithm*, ISSAC 2009.

