---
slug: coinduction-as-a-proof-technique
title: "Coinduction as a Proof Technique: Bisimulation on Greatest Fixed Points"
date: 2026-12-06T18:00:00
authors: [hpc]
tags: [coinduction, semantics, generic-programming]
---

Values of a greatest fixed point may have infinite depth, and equality on them cannot be established
by structural recursion. The appropriate equality is observational: two values are equal when no
finite sequence of observations distinguishes them. The coinduction principle reduces a proof of such
an equality to the construction of a relation that is closed under a single step of observation.

<!-- truncate -->

This essay develops the principle generically over a base functor $F$, gives an elementary soundness
argument in terms of finite approximants, works through several proofs on the expression functor of
the [earlier](/essays/inductive-and-coinductive-data-structures)
[essays](/essays/hylomorphisms-over-a-base-functor), and characterises what a bounded observation can
and cannot establish.

## Setting

The greatest fixed point of a base functor is encoded as before, here with the expression functor:

```cpp
template <typename A> struct Const { int val; };
template <typename A> struct Add   { Box<A> left, right; };
template <typename A> struct Mul   { Box<A> left, right; };

template <typename A>
using ExprF = std::variant<Const<A>, Add<A>, Mul<A>>;
```

```cpp
template <template <typename> class F>
struct CoFix {
    std::function<F<CoFix<F>>()> unfold;
};

using ExprStream = CoFix<ExprF>;
```

Every closure stored in a `CoFix` is assumed to be pure: invoking `unfold()` twice on the same value
yields layers with the same constructor, the same non-recursive data, and children that are again
pure. Without this assumption a `CoFix` value does not denote a single behaviour, and none of the
reasoning below applies.

The generic constructions require three operations on the functor. The first is its action on
morphisms, `fmap`:

```cpp
template <typename B, typename A, typename Fn>
ExprF<B> fmap(Fn f, const ExprF<A>& x) {
    return std::visit(overloaded{
        [](const Const<A>& c) -> ExprF<B> { return Const<B>{c.val}; },
        [&](const Add<A>& a) -> ExprF<B> {
            return Add<B>{make_box<B>(f(*a.left)), make_box<B>(f(*a.right))};
        },
        [&](const Mul<A>& m) -> ExprF<B> {
            return Mul<B>{make_box<B>(f(*m.left)), make_box<B>(f(*m.right))};
        },
    }, x);
}
```

The second, `zip`, attempts to pair two layers position by position. It succeeds exactly when the
layers carry the same constructor and the same non-recursive data:

```cpp
template <typename A, typename B>
std::optional<ExprF<std::pair<A, B>>> zip(const ExprF<A>& x, const ExprF<B>& y) {
    using P = std::pair<A, B>;
    using R = std::optional<ExprF<P>>;
    if (x.index() != y.index()) return std::nullopt;
    return std::visit(overloaded{
        [&](const Const<A>& c) -> R {
            if (c.val != std::get<Const<B>>(y).val) return std::nullopt;
            return ExprF<P>{Const<P>{c.val}};
        },
        [&](const Add<A>& a) -> R {
            const auto& b = std::get<Add<B>>(y);
            return ExprF<P>{Add<P>{make_box<P>(P{*a.left, *b.left}),
                                   make_box<P>(P{*a.right, *b.right})}};
        },
        [&](const Mul<A>& a) -> R {
            const auto& b = std::get<Mul<B>>(y);
            return ExprF<P>{Mul<P>{make_box<P>(P{*a.left, *b.left}),
                                   make_box<P>(P{*a.right, *b.right})}};
        },
    }, x);
}
```

The third, `every`, tests a predicate on all recursive positions of a layer:

```cpp
template <typename A, typename Pred>
bool every(Pred p, const ExprF<A>& x) {
    return std::visit(overloaded{
        [](const Const<A>&) { return true; },
        [&](const Add<A>& a) { return p(*a.left) && p(*a.right); },
        [&](const Mul<A>& m) { return p(*m.left) && p(*m.right); },
    }, x);
}
```

The proof method uses nothing else that is specific to the functor. Every definition that belongs to
it is written once and applies to any functor providing these operations.

## Relation lifting

Given a relation $R$ on `CoFix<F>`, its lifting relates two layers of type `F<CoFix<F>>` when they
agree in constructor and data and every pair of corresponding children lies in $R$ (Hermida and
Jacobs, 1998):

```cpp
template <typename Layer, typename Rel>
bool lift(const Rel& rel, const Layer& x, const Layer& y) {
    auto z = zip(x, y);
    return z && every(
        [&](const auto& p) { return rel(p.first, p.second); }, *z);
}
```

Lifting induces an operator on relations over `CoFix<F>`:

$$
\Phi(R) = \{(x, y) \mid \mathrm{lift}(R,\; x.\mathrm{unfold}(),\; y.\mathrm{unfold}())\}.
$$

$\Phi(R)$ relates two values exactly when one observation of each yields matching layers whose
children are related by $R$. The operator is monotone,

$$
R \subseteq S \implies \Phi(R) \subseteq \Phi(S),
$$

since `lift` only tests membership of children in the relation.

## Bisimulation and bisimilarity

A relation $R$ on `CoFix<F>` is a *bisimulation* if $R \subseteq \Phi(R)$.

<figure>

![One step of a bisimulation: related values unfold to matching layers with related children](./figures/bisimulation-step.svg)

<figcaption>Figure 1. The condition on one pair of a bisimulation. The layers must match, and the pairs (a, c) and (b, d) must again lie in R.</figcaption>
</figure>

*Bisimilarity*, written $\sim$, is the union of all bisimulations:

$$
{\sim} = \bigcup \{R \mid R \subseteq \Phi(R)\}.
$$

Since $\Phi$ is monotone on the complete lattice of relations over `CoFix<F>`, the Knaster–Tarski
theorem gives that $\sim$ is the greatest fixed point of $\Phi$, ${\sim} = \nu\Phi$ (Tarski, 1955).
The construction mirrors the one that produced `CoFix<F>` itself. The type is the greatest fixed
point of $F$, and its equality is the greatest fixed point of the lifting of $F$ to relations.

The *coinduction principle* is the statement

$$
R \subseteq \Phi(R) \implies R \subseteq {\sim}.
$$

It is immediate from the definition of $\sim$ as a union. Its content lies in the shape of the
obligation. To prove $x \sim y$, it suffices to find some relation containing $(x, y)$ and to check,
for each of its pairs, a condition that inspects only one layer.

Bisimilarity is an equivalence relation. Purity of the stored closures makes the identity relation a
bisimulation, and since `zip` is symmetric up to the exchange of components, the converse of a
bisimulation is again one. For transitivity, observe that in a composite of two bisimulations the
intermediate value fixes a single constructor and its data. The outer pair therefore agrees on both,
and the composite is itself a bisimulation.

The relation $\sim$ is the appropriate equality on `CoFix<F>` as encoded in C++. Distinct closures
with distinct code may denote the same behaviour, and `std::function` provides no equality between
them. The behaviour of a value is its image in the final $F$-coalgebra. For functors that preserve
weak pullbacks, two values have the same image if and only if they are bisimilar (Rutten, 2000).
Every polynomial functor preserves weak pullbacks, and `ExprF` is polynomial.

## Soundness through finite approximants

The coinduction principle can also be justified without appeal to Knaster–Tarski, by comparison with
a family of decidable approximations. Define

$$
{\sim_0} = \mathrm{CoFix}\langle F\rangle \times \mathrm{CoFix}\langle F\rangle,
\qquad
{\sim_{k+1}} = \Phi({\sim_k}).
$$

The relation $x \sim_k y$ states that $x$ and $y$ agree on all observations of depth at most $k$. The
definition translates directly into code:

```cpp
template <typename S>
bool eq_upto(int k, const S& x, const S& y) {
    if (k == 0) return true;
    return lift(
        [&](const S& a, const S& b) { return eq_upto(k - 1, a, b); },
        x.unfold(), y.unfold());
}
```

For productive values, `eq_upto(k, x, y)` terminates for every $k$ and decides $x \sim_k y$.

**Proposition.** If $R$ is a bisimulation, then $R \subseteq {\sim_k}$ for every $k \in \mathbb{N}$.

*Proof.* By induction on $k$. The case $k = 0$ is trivial. If $R \subseteq {\sim_k}$, then monotonicity
of $\Phi$ gives

$$
R \subseteq \Phi(R) \subseteq \Phi({\sim_k}) = {\sim_{k+1}}. \qquad \blacksquare
$$

The induction on observation depth is carried out once. Each individual bisimulation proof inherits
it and need not repeat it.

The converse direction requires a property of the functor. For a polynomial functor such as `ExprF`,
the final coalgebra is the limit of the final sequence at stage $\omega$ (Barr, 1993), and
consequently

$$
{\sim} = \bigcap_{k \in \mathbb{N}} {\sim_k}.
$$

Two values are then bisimilar exactly when they agree at every finite depth. For general finitary
functors the final sequence may require stages beyond $\omega$ to stabilise (Worrell, 2005), and the
intersection of the finite approximants can be strictly larger than $\sim$.

## Two constructions of mul_chain

The direct corecursive definition is that of the earlier essays:

```cpp
ExprStream mul_chain(int n) {
    return CoFix<ExprF>{[n]() -> ExprF<ExprStream> {
        return Mul<ExprStream>{
            make_box<ExprStream>(CoFix<ExprF>{[n]() -> ExprF<ExprStream> {
                return Const<ExprStream>{n};
            }}),
            make_box<ExprStream>(mul_chain(n + 1))
        };
    }};
}
```

The second construction uses the generic unfold induced by a coalgebra, with a coalgebra on an
explicit seed type:

```cpp
template <typename Seed, typename Coalg>
ExprStream unfold(Coalg coalg, Seed s) {
    return ExprStream{[coalg, s]() -> ExprF<ExprStream> {
        return fmap<ExprStream>(
            [&](const Seed& t) { return unfold(coalg, t); }, coalg(s));
    }};
}

struct ChainSeed { bool leaf; int n; };

auto chain = [](ChainSeed s) -> ExprF<ChainSeed> {
    if (s.leaf) return Const<ChainSeed>{s.n};
    return Mul<ChainSeed>{
        make_box<ChainSeed>(ChainSeed{true, s.n}),
        make_box<ChainSeed>(ChainSeed{false, s.n + 1})};
};
```

Write $u_n$ for `unfold(chain, {false, n})`, $l_n$ for `unfold(chain, {true, n})`, and $c_n$ for the
left child of `mul_chain(n).unfold()`.

**Claim.** $u_n \sim \mathrm{mul\_chain}(n)$ for all $n \in \mathbb{Z}$.

Unfolding each value once, directly from the definitions, gives

$$
\begin{aligned}
u_n.\mathrm{unfold}() &= \mathrm{Mul}\{l_n,\; u_{n+1}\} \\
l_n.\mathrm{unfold}() &= \mathrm{Const}\{n\} \\
\mathrm{mul\_chain}(n).\mathrm{unfold}() &= \mathrm{Mul}\{c_n,\; \mathrm{mul\_chain}(n+1)\} \\
c_n.\mathrm{unfold}() &= \mathrm{Const}\{n\}
\end{aligned}
$$

The first line follows from the definition of `unfold`: `chain` produces a `Mul` layer over the seeds
`{true, n}` and `{false, n+1}`, and `fmap` replaces each seed by its unfold. Define

$$
R = \{(u_n, \mathrm{mul\_chain}(n)) \mid n \in \mathbb{Z}\} \cup \{(l_n, c_n) \mid n \in \mathbb{Z}\}.
$$

<figure>

![The two constructions unfolding in step, with dashed lines joining related states](./figures/related-chains.svg)

<figcaption>Figure 2. The relation R of the claim. Solid arrows are children, dashed lines are pairs of R. Every pair of corresponding children is joined by a dashed line.</figcaption>
</figure>

For pairs of the first kind, both components unfold to `Mul`. `zip` succeeds and produces the child
pairs $(l_n, c_n)$ and $(u_{n+1}, \mathrm{mul\_chain}(n+1))$, both in $R$. For pairs of the second
kind, both components unfold to `Const{n}`. `zip` succeeds with identical data, and `every` holds
vacuously since `Const` has no recursive positions.

Thus $R$ is a bisimulation and the claim follows by coinduction. The proof treats `int` as
$\mathbb{Z}$. Overflow, which is undefined behaviour, occurs at the same index in both definitions.

## The same proof as a coalgebra morphism

The relation $R$ has a particular form. Define $m : \mathrm{ChainSeed} \to \mathrm{ExprStream}$ by

$$
m(\{\mathrm{false}, n\}) = \mathrm{mul\_chain}(n), \qquad m(\{\mathrm{true}, n\}) = c_n.
$$

Then $R = \{(\mathrm{unfold}(\mathrm{chain}, s),\; m(s)) \mid s \in \mathrm{ChainSeed}\}$. A function
of this kind is a coalgebra morphism, up to bisimilarity, from $(\mathrm{ChainSeed}, \mathrm{chain})$
to $(\mathrm{ExprStream}, \mathrm{unfold})$ when, for all $s$,

$$
\mathrm{lift}({\sim},\; m(s).\mathrm{unfold}(),\; \mathrm{fmap}(m)(\mathrm{chain}(s))).
$$

Observing $m(s)$ must agree with first applying the coalgebra and then mapping $m$ over the children.
For the definition above,

$$
\begin{aligned}
m(\{\mathrm{false}, n\}).\mathrm{unfold}() &= \mathrm{Mul}\{c_n,\; \mathrm{mul\_chain}(n+1)\} \\
  &= \mathrm{fmap}(m)(\mathrm{Mul}\{\{\mathrm{true}, n\}, \{\mathrm{false}, n+1\}\}) \\
m(\{\mathrm{true}, n\}).\mathrm{unfold}() &= \mathrm{Const}\{n\} = \mathrm{fmap}(m)(\mathrm{Const}\{n\})
\end{aligned}
$$

The function `unfold(chain, ·)` is a coalgebra morphism by construction, since its definition applies
`fmap` of itself to `chain(s)`. Any two coalgebra morphisms $m, m'$ from the same coalgebra into
`CoFix<F>` satisfy $m(s) \sim m'(s)$ for all $s$, because the relation $\{(m(s), m'(s))\}$ is a
bisimulation [up to bisimilarity](#bisimulation-up-to). This is the uniqueness property of the final
coalgebra, read up to $\sim$.

The result is a reusable proof pattern. To show that a hand-written corecursive definition agrees
with the unfold of a coalgebra, it is enough to establish that the two agree after one step.

## Compositional reasoning

Consider the operation that exchanges the children of every binary node, at every depth:

```cpp
ExprStream mirror(const ExprStream& x) {
    return ExprStream{[x]() -> ExprF<ExprStream> {
        return std::visit(overloaded{
            [](const Const<ExprStream>& c) -> ExprF<ExprStream> {
                return Const<ExprStream>{c.val};
            },
            [](const Add<ExprStream>& a) -> ExprF<ExprStream> {
                return Add<ExprStream>{
                    make_box<ExprStream>(mirror(*a.right)),
                    make_box<ExprStream>(mirror(*a.left))};
            },
            [](const Mul<ExprStream>& m) -> ExprF<ExprStream> {
                return Mul<ExprStream>{
                    make_box<ExprStream>(mirror(*m.right)),
                    make_box<ExprStream>(mirror(*m.left))};
            },
        }, x.unfold());
    }};
}
```

`mirror` is productive because each invocation of `unfold()` on its result performs one observation
of the argument and returns one layer.

**Proposition (involution).** $\mathrm{mirror}(\mathrm{mirror}(x)) \sim x$ for all $x$.

*Proof.* Let $R = \{(\mathrm{mirror}(\mathrm{mirror}(x)), x) \mid x \in \mathrm{ExprStream}\}$. If
`x.unfold()` is `Const{v}`, both components unfold to `Const{v}`. If it is `Add{a, b}`, then
`mirror(x)` unfolds to `Add{mirror(b), mirror(a)}`, and a second application gives

$$
\mathrm{mirror}(\mathrm{mirror}(x)).\mathrm{unfold}() =
\mathrm{Add}\{\mathrm{mirror}(\mathrm{mirror}(a)),\; \mathrm{mirror}(\mathrm{mirror}(b))\}.
$$

The child pairs $(\mathrm{mirror}(\mathrm{mirror}(a)), a)$ and
$(\mathrm{mirror}(\mathrm{mirror}(b)), b)$ lie in $R$. The case of `Mul` is identical. $\blacksquare$

**Proposition (congruence).** $x \sim y \implies \mathrm{mirror}(x) \sim \mathrm{mirror}(y)$.

*Proof.* Let $R = \{(\mathrm{mirror}(x), \mathrm{mirror}(y)) \mid x \sim y\}$. Since $\sim$ is a fixed
point of $\Phi$, $x \sim y$ gives layers with equal constructors, equal data and bisimilar children.
`mirror` exchanges the children of both layers in the same way, so the resulting child pairs have the
form $(\mathrm{mirror}(x'), \mathrm{mirror}(y'))$ with $x' \sim y'$, and they lie in $R$. $\blacksquare$

Bisimulation proofs compose. With the claim of the previous sections and the transitivity of $\sim$,

$$
\mathrm{mirror}(\mathrm{mirror}(u_n)) \sim u_n \sim \mathrm{mul\_chain}(n).
$$

## Bisimulation up to

For larger examples the relation that makes a direct proof work can become unwieldy, since every
intermediate pair reachable by observation must be included explicitly. Up-to techniques weaken the
obligation. A relation $R$ is a bisimulation up to bisimilarity if

$$
R \subseteq \Phi({\sim} \circ R \circ {\sim}),
$$

so that the children produced by one observation need only be related by $R$ after each side is
rewritten along bisimilarities already established. Every bisimulation up to $\sim$ is contained in
$\sim$. More generally, a function $g$ on relations yields a sound up-to technique,

$$
R \subseteq \Phi(g(R)) \implies R \subseteq {\sim},
$$

whenever $g$ is compatible with $\Phi$, and compatible functions are closed under composition, union
and iteration (Pous and Sangiorgi, 2012). Up to equivalence, up to congruence with respect to
operations such as `mirror`, and up to $\sim$ all arise in this way.

## Limits of bounded observation

`eq_upto` is the executable counterpart of the proofs above, and the function that the tests of a
coinductive library would use. Its relationship to $\sim$ is exact:

$$
\begin{aligned}
\mathrm{eq\_upto}(k, x, y) &\iff x \sim_k y \\
\neg\,\mathrm{eq\_upto}(k, x, y) &\implies x \not\sim y \\
\forall k \in \mathbb{N}.\; \mathrm{eq\_upto}(k, x, y) &\iff x \sim y
\end{aligned}
$$

A single positive answer establishes only the first line. The following stream coincides with
`mul_chain` up to a chosen index and then terminates:

```cpp
ExprStream cut_chain(int n, int m) {
    return CoFix<ExprF>{[n, m]() -> ExprF<ExprStream> {
        if (n == m) return Const<ExprStream>{0};
        return Mul<ExprStream>{
            make_box<ExprStream>(CoFix<ExprF>{[n]() -> ExprF<ExprStream> {
                return Const<ExprStream>{n};
            }}),
            make_box<ExprStream>(cut_chain(n + 1, m))
        };
    }};
}
```

<figure>

![Two chains that agree up to index m minus one and differ at index m](./figures/finite-observation.svg)

<figcaption>Figure 3. The right spines of <code>mul_chain(1)</code> and <code>cut_chain(1, m)</code>, with left children omitted. An observation of depth k &lt; m stays left of the dashed line and cannot separate them.</figcaption>
</figure>

For $m \ge 1$, `mul_chain(1)` and `cut_chain(1, m)` produce `Mul` layers with identical left children
along the right spine until index $m$, where `cut_chain` produces `Const{0}`. Consequently

$$
\mathrm{eq\_upto}(k,\, \mathrm{mul\_chain}(1),\, \mathrm{cut\_chain}(1, m)) \iff k < m.
$$

For each bound $k$, the value `cut_chain(1, k + 1)` agrees with `mul_chain(1)` to depth $k$ and is not
bisimilar to it. For every $k$ there is a value that escapes the test, and no single $k$ suffices for
all values.

The limitation is intrinsic. Given an arbitrary program $P$, a pure productive stream can emit `Mul`
layers while simulating $P$ step by step and emit `Const{0}` once $P$ halts. That stream is bisimilar
to a fixed infinite chain exactly when $P$ does not halt. Bisimilarity of arbitrary `CoFix` values is
therefore undecidable. Running `eq_upto` for increasing $k$ semi-decides non-bisimilarity, and no
procedure semi-decides bisimilarity in general.

The two techniques serve different purposes. `eq_upto` can refute an equivalence by finding a
counterexample within its bound, which makes it useful for testing. A bisimulation establishes the
equivalence at all depths. When only finitely many states are reachable, the bisimulation can be
found mechanically, which is the subject of
[Equality of Infinite Trees](/essays/equality-of-infinite-trees).

## Dependence on the base functor

The definitions of `lift`, $\Phi$ and `eq_upto`, the coinduction principle, the coalgebra-morphism
pattern and the up-to techniques are parametric in $F$. They apply unchanged to any base functor
equipped with `fmap`, `zip` and `every`, such as rose-tree layers and stream layers.

The results depend on two properties of $F$. The first is monotonicity of the lifting defined by
`zip` and `every`, which holds for every lifting of that form. The second is required only for the
characterisation of $\sim$ as the intersection of the approximants: the final sequence of $F$ must
converge at stage $\omega$. Every polynomial functor satisfies this condition.

## References

- M. Barr, *Terminal Coalgebras in Well-Founded Set Theory*, Theoretical Computer Science 114(2), 1993.
- T. Coquand, *Infinite Objects in Type Theory*, TYPES, 1993.
- C. Hermida and B. Jacobs, *Structural Induction and Coinduction in a Fibrational Setting*,
  Information and Computation 145(2), 1998.
- B. Jacobs and J. Rutten, *A Tutorial on (Co)Algebras and (Co)Induction*, Bulletin of the EATCS 62,
  1997.
- D. Pous and D. Sangiorgi, *Enhancements of the Bisimulation Proof Method*, in Advanced Topics in
  Bisimulation and Coinduction, Cambridge University Press, 2012.
- J. J. M. M. Rutten, *Universal Coalgebra: A Theory of Systems*, Theoretical Computer Science 249(1),
  2000.
- D. Sangiorgi, *Introduction to Bisimulation and Coinduction*, Cambridge University Press, 2011.
- A. Tarski, *A Lattice-Theoretical Fixpoint Theorem and Its Applications*, Pacific Journal of
  Mathematics 5(2), 1955.
- J. Worrell, *On the Final Sequence of a Finitary Set Functor*, Theoretical Computer Science
  338(1–3), 2005.
- *beman.tree_algorithms*, source code, [github.com/HanielUlises/tree-algorithms](https://github.com/HanielUlises/tree-algorithms).
