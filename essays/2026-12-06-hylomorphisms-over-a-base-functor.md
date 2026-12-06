---
slug: hylomorphisms-over-a-base-functor
title: "Hylomorphisms over a Base Functor in C++23"
date: 2026-12-06T10:00:00
authors: [hpc]
tags: [generic-programming, recursion, performance]
---

Given an unfold and a fold over the same base functor, the composite fold ∘ unfold admits a fused
definition in which the intermediate structure is never built. That composite is the hylomorphism.

<!-- truncate -->

The base functor is `ExprF` from
[Inductive and Coinductive Data Structures](/essays/inductive-and-coinductive-data-structures). The
only additional piece required is its functorial action:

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

## The hylomorphism equation

Given a coalgebra `coalg : Seed → ExprF<Seed>` and an algebra `alg : ExprF<R> → R`, a hylomorphism
is a function $h : \mathrm{Seed} \to R$ satisfying

$$
h = \mathrm{alg} \circ \mathrm{fmap}(h) \circ \mathrm{coalg}.
$$

<figure>

![Commuting square of the hylomorphism equation](./figures/hylomorphism-square.svg)

<figcaption>Figure 1. The hylomorphism equation, with c the coalgebra, α the algebra, S the type of seeds and R the type of results. The path along the bottom defines the arrow at the top.</figcaption>
</figure>

Read as a definition, the equation is a program:

```cpp
template <typename R, typename Seed, typename Alg, typename Coalg>
R hylo(const Alg& alg, const Coalg& coalg, const Seed& s) {
    auto layer = fmap<R>(
        [&](const Seed& t) { return hylo<R>(alg, coalg, t); }, coalg(s));
    return std::visit(alg, layer);
}
```

## Example

A coalgebra that bisects a non-empty integer interval, composed with the evaluation algebra `eval`,
computes the product of a range by divide and conquer:

```cpp
using Range = std::pair<int, int>;

// Requires r.first <= r.second.
auto split = [](Range r) -> ExprF<Range> {
    auto [lo, hi] = r;
    if (lo == hi) return Const<Range>{lo};
    int mid = lo + (hi - lo) / 2;
    return Mul<Range>{make_box<Range>(Range{lo, mid}),
                      make_box<Range>(Range{mid + 1, hi})};
};

int p = hylo<int>(eval, split, Range{1, 10});  // 3628800
```

<figure>

![Call tree of hylo on the range one to four, with the product returned at each call](./figures/call-tree.svg)

<figcaption>Figure 2. Calls made by <code>hylo</code> on [1, 4]. Each box gives the seed and the value returned. The tree exists only as this pattern of calls.</figcaption>
</figure>

No `ExprTree` is materialised. Each active frame holds a single layer, and the calls of `hylo` trace
exactly the tree that `unfold_fix` would have produced and `fold_fix` would have consumed. The
recursion depth in this instance is logarithmic in the length of the interval. This is deforestation
in the sense of Wadler, obtained here from the shape of the equation.

The layers themselves are not free. `Box` allocates each child of a layer on the heap even though
the layer is discarded immediately, so this version still performs two allocations per `Mul` in the
layer of seeds and two in the layer of results. Storing children inline wherever their type is
complete removes them.

## Termination

The hylomorphism equation does not in general determine a unique $h$. A coalgebra for which the
equation has exactly one solution for every algebra is called recursive. Well-foundedness of the
coalgebra, meaning that no seed admits an infinite unfolding, is a sufficient condition.

On non-empty intervals `split` is well-founded, since each seed in a `Mul` layer denotes a strictly
shorter non-empty interval than its parent. The restriction matters. From the empty interval
$(1, 0)$ the coalgebra reaches $(2, 0)$, which has itself as a child, and the recursion does not
end. The condition $lo \le hi$ is a precondition of the coalgebra, and in C++26 it can be written as
a contract assertion.

A coalgebra generating `mul_chain` places the seed $n + 1$ in a recursive position without bound. The
corresponding call to `hylo` diverges and, in practice, exhausts the stack.

The termination obligation therefore rests entirely with the coalgebra. Any total algebra may be
used, and well-foundedness of the unfolding must be established independently. The hylomorphism
occupies a position between the two fixed points: its control structure is that of a fold over
`Fix`, and its applicability is determined by a property of the coalgebra that would otherwise
generate a `CoFix`.

## References

- E. Meijer, M. Fokkinga and R. Paterson, *Functional Programming with Bananas, Lenses, Envelopes and
  Barbed Wire*, FPCA 1991.
- P. Wadler, *Deforestation: Transforming Programs to Eliminate Trees*, Theoretical Computer Science
  73(2), 1990.
