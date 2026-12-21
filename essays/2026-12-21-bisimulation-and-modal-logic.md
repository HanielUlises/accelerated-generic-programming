---
slug: bisimulation-and-modal-logic
title: Bisimulation and Modal Logic
authors: [hpc]
tags: [finite-model-theory, coinduction, model-checking, hpc]
date: 2026-12-21T15:00:00
---

[Colour Refinement and Two-Variable Logic](/essays/colour-refinement-and-two-variable-logic)
separated vertices by the number of neighbours of each colour. If only the presence of a colour
counts, and not how often it occurs, the stable partition is bisimilarity, and the corresponding
logic is modal logic.

<!-- truncate -->

A theorem of van Benthem states that this logic is no accidental choice. It contains every
first-order property that bisimulation cannot detect. Rosen proved that the statement remains true
when only finite structures are considered. This note implements both sides and tests where the
theorem applies.

## Two definitions

A structure is a directed graph whose states carry labels. A relation $R$ between states is a
bisimulation when, for every pair $(x, y) \in R$,

- $x$ and $y$ have the same label;
- every successor of $x$ is related to some successor of $y$;
- every successor of $y$ is related to some successor of $x$.

Two states are bisimilar when some bisimulation relates them.

<figure>

![A state with two successors is bisimilar to a state with one](./figures/bisimilar-pair.svg)

<figcaption>Figure 1. The states x and y are bisimilar, and the dashed lines form a bisimulation. Colour refinement separates them, since x has two successors and y has one.</figcaption>
</figure>

Formulas of modal logic are built from labels, negation, conjunction and one operator. The formula
$\Diamond\varphi$ holds at a state when $\varphi$ holds at some successor. It is a restricted
quantifier,

$$
x \models \Diamond\varphi \iff \exists y\, \bigl(E(x,y) \wedge y \models \varphi\bigr),
$$

so every modal formula can be written in first-order logic. The dual $\Box\varphi$ abbreviates
$\neg\Diamond\neg\varphi$.

## One line of difference

The two refinements share their implementation. Before the colours of the neighbours are compared,
repetitions are removed or kept:

```cpp
enum class Count { no, yes };

template <Count C>
void view(const Graph& g, const std::vector<Color>& color,
          std::size_t v, std::vector<Color>& out) {
    out.clear();
    for (Vertex w : g.row(v)) out.push_back(color[w]);
    std::sort(out.begin(), out.end());
    if constexpr (C == Count::no)
        out.erase(std::unique(out.begin(), out.end()), out.end());
}
```

With `Count::yes` the result corresponds to two-variable logic with counting. With `Count::no` it
corresponds to modal logic.

## From states to formulas

Two bisimilar states satisfy the same modal formulas, by induction on the formula. Hennessy and
Milner proved the converse for structures with finitely many successors at each state. On a finite
structure the converse is constructive. Each class $C$ of the partition after $k$ rounds is defined
by a formula $\chi_k(C)$ of depth at most $k$. For a state $v$ in $C$ with label $\ell$,

$$
\chi_{k+1}(C) \;=\; \ell \;\wedge \bigwedge_{D \text{ seen by } v} \Diamond\chi_k(D)
\;\wedge \bigwedge_{D \text{ not seen by } v} \neg\Diamond\chi_k(D).
$$

The program builds these formulas and evaluates them with a model checker that knows nothing of the
partition. On 400 random structures, at every depth, each formula held at exactly the states of its
class.

The formulas share their subformulas, and are stored as a table in which each entry refers to
earlier ones. Written out in full they can grow exponentially with the depth.

## The theorem

Let $\varphi(x)$ be a first-order formula of quantifier rank $q$. Call it invariant under
bisimulation when it never distinguishes two bisimilar states.

**Theorem** (van Benthem, 1976; Rosen, 1997). A first-order formula is invariant under bisimulation
if and only if it is equivalent to a modal formula. The statement holds over all structures, and
also when both invariance and equivalence refer only to finite structures.

The finite version does not follow from the general one. A formula may be invariant on finite
structures without being invariant on infinite ones, and the original proof uses the compactness
theorem, which fails in the finite. Otto later gave a proof that covers both cases and bounds the
modal depth by $2^q - 1$, which is optimal.

## An exhaustive experiment

Whether a property is invariant on structures with at most $N$ states can be decided by
enumeration. All labelled directed graphs with at most four states, one label $P$, and one
distinguished state give 4,206,724 cases. Their disjoint union is a single graph, and one refinement
decides bisimilarity between any two of the cases. They fall into 59,144 classes.

A property is invariant when it is constant on every class. When it is, the first round whose
partition already has this property gives the least modal depth that defines it. The table shows that
depth, or a dash when the property is not invariant.

| Property of x | N = 2 | N = 3 | N = 4 |
| --- | --- | --- | --- |
| Some successor is in P | 1 | 1 | 1 |
| Every successor has a successor in P | 2 | 2 | 2 |
| A state in P is reachable | 1 | 2 | 3 |
| There is an edge from x to itself | — | — | — |
| x has at least two successors | — | — | — |
| x lies on a closed walk of length three | — | — | — |
| x has a predecessor | — | — | — |

The rows show the three possible cases.

The first two properties are invariant and first-order. Their depth does not change with $N$, as the
theorem requires.

The last four are first-order but not invariant. Loops, counting, cycles and predecessors are the
features that modal logic cannot express.

Reachability is invariant, but the depth it needs grows with $N$. Along a path of $N$ states whose
last state is in $P$, every step is needed. No single modal formula defines it for all $N$, and by
the theorem no first-order formula does either. The theorem thus gives a short proof that
reachability of a label is not expressible in first-order logic, even on finite structures.

The table is evidence for structures of at most four states only. The general claims rest on the
theorem.

## Checking the quotient

Since modal formulas do not distinguish bisimilar states, they can be evaluated on the quotient,
which has one state per class. Consider $n$ processes that share a lock. Each is idle, waiting, or
holding the lock, and a step changes one process. The labels record only whether some process waits
and whether the lock is held. The system has $(n+2)\,2^{n-1}$ states. The quotient has $2n+1$.

<figure>

![Quotient of the lock with three processes, seven states](./figures/mutex-quotient.svg)

<figcaption>Figure 2. The quotient for three processes. Twenty states reduce to seven. The number in a state counts the waiting processes, a quantity that the refinement discovers, since the labels do not contain it. Vertical arrows are releases and diagonal arrows are entries.</figcaption>
</figure>

<figure>

![States and time against the number of processes, for the system and its quotient](./figures/quotient-size-time.svg)

<figcaption>Figure 3. Left, states of the system and of the quotient. Right, time to compute the quotient, and to check one formula of modal depth 20 on each. Vertical axes are logarithmic.</figcaption>
</figure>

With 18 processes the system has 2,621,440 states and 27 million edges, and the quotient has 37
states. The formula, which asks whether the lock can be taken within 20 steps while some process
waits, takes 139 ms on the system with eight threads and 0.065 ms on the quotient with one.
Both evaluations agreed at every state.

Computing the quotient takes 666 ms. It pays for itself from the fifth formula of this size onwards,
and for a single formula it does not. The complete system must also be built first, so the
technique as presented saves time but not memory.

<small>Intel Core i7-10870H, 8 cores, GCC 14.3.0, `-O3 -march=native`, OpenMP. Minimum of 3 to 7
repetitions, on a machine that was running other work at the same time.</small>

## Limits

The modal logic used here looks only forward and only a fixed number of steps. Properties such as
reachability need fixed points. The modal $\mu$-calculus adds them and is still invariant under
bisimulation. By a theorem of Janin and Walukiewicz it is to monadic second-order logic what modal
logic is to first-order logic. Colcombet, Doumane and Kuperberg proved the corresponding statement
over finite structures in 2025.

The theorems are classical and the experiments are not evidence for them beyond the sizes stated.
The code and the tests are in the [`main` branch](https://github.com/HanielUlises/accelerated-generic-computation/tree/main/finite-model-theory) of this site's repository.

## References

- J. van Benthem, *Modal Correspondence Theory*, PhD thesis, University of Amsterdam, 1976.
- M. Hennessy and R. Milner, *Algebraic Laws for Nondeterminism and Concurrency*, Journal of the ACM
  32(1), 1985.
- D. Janin and I. Walukiewicz, *On the Expressive Completeness of the Propositional Mu-Calculus with
  Respect to Monadic Second Order Logic*, CONCUR, 1996.
- E. Rosen, *Modal Logic over Finite Structures*, Journal of Logic, Language and Information 6, 1997.
- M. Otto, *Elementary Proof of the van Benthem–Rosen Characterisation Theorem*, TU Darmstadt, 2004.
- T. Colcombet, A. Doumane and D. Kuperberg, *Tree Algebras and Bisimulation-Invariant MSO on Finite
  Graphs*, ICALP, 2025.
