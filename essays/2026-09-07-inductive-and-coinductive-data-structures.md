---
slug: inductive-and-coinductive-data-structures
title: "Inductive and Coinductive Data Structures"
authors: [hpc]
tags: [coinduction, generic-programming, semantics]
---

Inductive and coinductive data can come from the same base functor. The functor commits to neither.
The difference lies entirely in the fixed point under which it is closed.

<!-- truncate -->

C++23 makes this explicit enough to write down. The construction follows
[beman.tree_algorithms](https://github.com/HanielUlises/tree-algorithms). One layer of an expression
tree is

```cpp
template <typename A> struct Const { int val; };
template <typename A> struct Add   { Box<A> left, right; };
template <typename A> struct Mul   { Box<A> left, right; };

template <typename A>
using ExprF = std::variant<Const<A>, Add<A>, Mul<A>>;
```

`Box<A>` is an owning indirection with value semantics. It keeps the type from having infinite size
once `A` sits in a recursive position. `ExprF` on its own is not recursive.

<figure>

![A finite expression tree beside an infinite chain of products whose tails are suspended](./figures/fix-and-cofix.svg)

<figcaption>Figure 1. Two closures of the same layer. Left, the finite tree of (1 + 2) × 3. Right, the first layers of an infinite product; dashed edges are suspended computations.</figcaption>
</figure>

## Least fixed point

```cpp
template <template <typename> class F>
struct Fix {
    F<Fix<F>> inner;
};

using ExprTree = Fix<ExprF>;
```

Every `ExprTree` has a finite derivation that ends at `Const`, so `fold_fix` can consume it from the
leaves up. The user supplies only the algebra for one layer:

```cpp
auto eval = overloaded{
    [](const Const<int>& c) { return c.val; },
    [](const Add<int>& a)   { return *a.left + *a.right; },
    [](const Mul<int>& m)   { return *m.left * *m.right; },
};
```

The recursion is written once, generically. Termination follows from structural decrease: each
recursive call receives a strict substructure of a tree that is finite by construction.

## Greatest fixed point

```cpp
template <template <typename> class F>
struct CoFix {
    std::function<F<CoFix<F>>()> unfold;
};

using ExprStream = CoFix<ExprF>;
```

Recursive positions become suspended computations, and values can have infinite derivations:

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

The value `mul_chain(n)` admits no finite normal form. Each invocation of `unfold()` yields one
additional `Mul` layer and defers the remainder of the structure.

Values of this kind are defined corecursively, from a seed and a generator for one layer. The
correctness condition for such definitions is productivity: every invocation of `unfold()` must
return after finitely many steps, exposing one further layer of observable structure before any
subsequent corecursive call is evaluated.

## Equality

Values of `Fix<F>` have finite depth, so their equality can be established by structural recursion
down to the base case. Values of `CoFix<F>` may have infinite depth, and equality on this type is
established by bisimulation.

A relation $R$ on `CoFix<F>` is a bisimulation if $R(x, y)$ implies that `x.unfold()` and
`y.unfold()` have the same constructor and data, and that their corresponding recursive positions
are again related by $R$. Values so related cannot be distinguished by any finite sequence of
observations. The method is developed in
[Coinduction as a Proof Technique](/essays/coinduction-as-a-proof-technique).

## Choosing the fixed point

The choice should be determined by whether the modelled process has a guaranteed finite extent.

| Finite extent, `Fix` | No guaranteed extent, `CoFix` |
| --- | --- |
| Expression trees | Lazily expanded search trees |
| Parse trees | Simulations without a fixed horizon |
| Data of bounded shape | Reactive and sensor-driven processes |

Modelling the second class with `Fix` imposes an artificial bound that is absent from the problem.
Modelling the first class with `CoFix` forfeits a termination guarantee that the problem affords.
