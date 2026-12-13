---
slug: equality-of-infinite-trees
title: Equality of Infinite Trees
authors: [hpc]
tags: [generic-programming, coinduction, constexpr, semantics]
---

The following declaration compiles.

```cpp
static_assert(same_language("(a|b)*", "(a*b*)*"));
```

It states that two regular expressions accept the same words. There are infinitely many words, and
the compiler enumerates none of them. This note describes the generic algorithm that decides the
question, the two operations it requires of a data type, and the limits of the method.

<!-- truncate -->

[Coinduction as a Proof Technique](/essays/coinduction-as-a-proof-technique) constructed
bisimulations by hand and showed that bisimilarity of arbitrary corecursive values is undecidable.
When only finitely many states are reachable, the relation can be computed.

## Layers, folds and coalgebras

A recursive type can be described by a single layer with the recursive positions left as a
parameter. For a functor $F$, a value of type $F(A)$ is one node whose children are values of type
$A$. Two kinds of function act on layers:

$$
\alpha : F(A) \to A, \qquad c : S \to F(S).
$$

The first is an algebra. Applied bottom-up, it folds a finite tree to a value. The second is a
coalgebra. It maps a state to one node and the states of its children, and says nothing about
whether the process ends.

For languages over $\{a, b\}$ the layer is

$$
F(A) = \{0, 1\} \times A \times A,
$$

which records whether the word read so far is accepted, and one child per letter.

```cpp
template <typename A>
struct LanguageF {
    bool             accepts;
    std::array<A, 2> next;

    friend constexpr auto
    operator<=>(const LanguageF&, const LanguageF&) = default;
};
```

This layer has no leaf, so no finite tree has this shape and no fold applies to it. Every tree of
shape $F$ is infinite, and each one is a language.

A regular expression is itself a finite tree. A fold over its syntax produces an automaton, and the
automaton is a coalgebra for $F$. Figure 1 shows the arrangement.

<figure>

![A fold maps the regular expression to an automaton, whose unfolding is the language](./figures/fold-unfold.svg)

<figcaption>Figure 1. The fold consumes the finite tree. Its result describes the infinite one.</figcaption>
</figure>

## Bisimulation

Two states are distinguishable if some path of child positions leads from them to nodes that
differ. They are bisimilar if no such path exists. A relation $R$ between states is a bisimulation
when every related pair $(x, y)$ has nodes of the same shape whose corresponding children are again
related. Two states are bisimilar exactly when some bisimulation relates them.

The definition yields a proof method. Assume that the two roots are related, compare one layer, and
add the pairs of children to the assumptions. If no comparison fails and no new pair appears, the
assumptions form a bisimulation. The argument is coinductive: returning to a pair already assumed
closes that branch.

Figure 2 applies it to two streams given by loops of two and three states. The first repeats
$1, 2$. The second repeats $1, 2, 1$.

<figure>

![Two looping streams and the sequence of state pairs compared, the fourth of which differs](./figures/product-search.svg)

<figcaption>Figure 2. Above, the two streams. Below, the pairs in the order compared. The fourth fails, and the path to it has length three, so the streams first differ at position three.</figcaption>
</figure>

## The algorithm

Recording every pair would cost up to $nm$ comparisons for $n$ and $m$ states. Hopcroft and Karp
observed that the assumed relation may be closed under equivalence without affecting the answer. The
assumptions are then the classes of a union-find structure, and a pair already in one class is
skipped. Each comparison merges two classes, so there are at most $n + m - 1$ of them.

If pairs are taken in breadth-first order, the first failure is at minimal depth. A skipped pair is
related through a chain of merged pairs, none deeper than itself. Any word that distinguishes the
skipped pair also distinguishes some link of that chain, so discarding the pair cannot hide a
shorter witness.

## What the layer must provide

The textbook definition of bisimulation for a functor uses a relational lifting, in effect a `zip`
for each layer, and the earlier essay asked for one. Requiring it from the user is unnecessary. A
structure-preserving map

$$
\mathrm{fmap} : (A \to B) \times F(A) \to F(B)
$$

suffices, together with a comparison on $F(\mathbb{N})$. Mapping a layer with a function that
records its argument and returns zero gives the shape of the node and the ordered list of its
children:

```cpp
auto shape = fmap(
    [&](const State& child) -> std::size_t {
        children.push_back(child);
        return 0;
    },
    layer);
```

Two nodes match when their shapes are equal, and their children then correspond by position. The
semantic requirement is that `fmap` visit the children in an order determined by the shape. The
compiler cannot check this. A layer whose children form an unordered set does not satisfy it.

The two sides of a comparison may have different state types. A tree linked by pointers can be
compared with one whose nodes are computed from integers, provided both produce the same layer.

## Canonical forms

A tree with finitely many distinct subtrees is called rational. Such a tree can be stored by keeping
each subtree once. Bisimilar states are merged by partition refinement: all states begin in one
class, and a class is split while its members have layers that disagree. The classes are then
numbered in breadth-first order from the root.

<figure>

![A loop of six states reduces to a loop of two](./figures/canonical-loop.svg)

<figcaption>Figure 3. A loop of six states and its canonical form, with the node numbers beside it. Any other presentation of the same stream reduces to the same two nodes.</figcaption>
</figure>

The numbering depends only on the tree. Two rational trees are therefore equal exactly when their
node arrays are equal, and `operator==` on the canonical form decides equality of the infinite
objects. A finite tree is also rational. Its canonical form shares every repeated subtree, which is
common-subexpression elimination without hashing.

## Contracts

C++26 contract assertions allow each algorithm to state what it guarantees. Building the canonical
form is the more expensive operation, and its specification can be decided by the cheaper one:

```cpp
template <template <typename> class F,
          typename Coalgebra, typename FMap, typename Seed>
constexpr auto unfold_rational(const Coalgebra& coalgebra,
                               const FMap& fmap,
                               const Seed& seed)
    -> RationalTree<F>
    post(tree : tree.unfolds_from(coalgebra, fmap, seed));
```

The comparison parameters are omitted here. The predicate calls the bisimulation algorithm, which
shares none of the refinement code. When refinement was deliberately stopped after one round, a
six-state chain collapsed to three states and the predicate returned false.

A contract checks the calls that are made. It is not a proof about the function, and this one does
not state that the result is minimal. Its predicate evaluates the coalgebra a second time, so the
coalgebra must have no side effects.

## Cost

| Input | States | Bisimulation (ms) | Canonical form (ms) |
| --- | --- | --- | --- |
| Random binary graph, each state duplicated | 10,000 | 4.8 | 4.9 |
| Random binary graph, each state duplicated | 100,000 | 81.1 | 85.6 |
| Chain | 1,001 | — | 15.7 |
| Chain | 2,001 | — | 67.5 |
| Chain | 4,001 | — | 295.9 |

Intel Core i7-10870H, one thread pinned to a core, `powersave` governor with frequency scaling
active; GCC 14.3.0, `-std=c++23 -O3 -march=native`; `steady_clock`, minimum of seven repetitions.
States are counted before merging, and about four fifths of those in the random graphs are reachable
from the root.

The first two rows compare a graph with a copy of itself in which edges are redirected at random
between duplicates. The chain is the unfavourable case for refinement. Each round separates one
further state, so $n$ states need $n$ rounds, and doubling $n$ multiplies the time by slightly more than four.
Hopcroft's partition refinement avoids this at the price of storing predecessors.

## Limits

Both procedures terminate only when finitely many states are reachable from the root. The type
system does not express this condition. A coalgebra that keeps producing new states exhausts memory
at run time, or the evaluation limit of the compiler in a constant expression.

States must also be comparable, since a state that cannot be recognised on a second visit can never
close a branch.

None of the mathematics is recent. The equivalence algorithm dates from 1971 and partition
refinement from 1956. The formulation over an arbitrary functor is standard in the theory of
coalgebras. The contribution of the language is that both algorithms can be written once, for any
layer with a map and a comparison, and evaluated during translation.

The implementation is part of
[tree-algorithms](https://github.com/HanielUlises/tree-algorithms). It was tested against a
direct computation of the definition on 4000 random pairs of cyclic graphs, and the regular
expression example against Python's `re` module on 1500 random pairs, including the length of the
witness.

## References

- E. F. Moore, *Gedanken-experiments on Sequential Machines*, Automata Studies, 1956.
- J. E. Hopcroft and R. M. Karp, *A Linear Algorithm for Testing Equivalence of Finite Automata*,
  Cornell University, 1971.
- J. J. M. M. Rutten, *Universal Coalgebra: A Theory of Systems*, Theoretical Computer Science
  249(1), 2000.
- J. Adámek, S. Milius and J. Velebil, *Iterative Algebras at Work*, Mathematical Structures in
  Computer Science 16(6), 2006.
- J. Berne, T. Doumler and A. Krzemieński, *Contracts for C++*, P2900.
