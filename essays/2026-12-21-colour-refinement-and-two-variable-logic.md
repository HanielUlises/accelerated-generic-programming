---
slug: colour-refinement-and-two-variable-logic
title: Colour Refinement and Two-Variable Logic
authors: [hpc]
tags: [graph-algorithms, finite-model-theory, parallelism, hpc]
date: 2026-12-21T12:00:00
---

Give every vertex of a graph the same colour. Then repeat: two vertices keep a common colour only if
they had one and see the same number of neighbours of each colour. The procedure stops when a round
separates nothing. It is known as colour refinement, or the one-dimensional Weisfeiler–Leman
algorithm, and what it can distinguish is described exactly by a fragment of first-order logic.

<!-- truncate -->

This note gives a parallel implementation, checks the correspondence with the logic by exhausting
all small graphs, and measures when working in rounds is a good idea.

## The algorithm

<figure>

![A tree on six vertices, coloured initially, after one round and after two](./figures/refinement-rounds.svg)

<figcaption>Figure 1. Refinement of a tree. The first round separates vertices by degree. The second separates the leaf attached to the centre from the other two. A third round changes nothing.</figcaption>
</figure>

Write $\chi_k(v)$ for the colour of $v$ after $k$ rounds. The rule is

$$
\chi_{k+1}(v) = \bigl(\chi_k(v),\ \{\!\{\, \chi_k(w) : w \in N(v) \,\}\!\}\bigr),
$$

where the double braces denote a multiset. This is the partition refinement used in
[Equality of Infinite Trees](/essays/equality-of-infinite-trees), with one change. There, a node
had ordered children and its signature was a tuple. Here the neighbours have no order, and only
their number matters.

A vertex can compute its new colour from the old colours alone, so a round is a parallel loop. The
multiset is reduced to a sum of hashes, which does not depend on the order of the neighbours and
keeps their multiplicity:

```cpp
#pragma omp for schedule(dynamic, 1024)
for (std::int64_t v = 0; v < n; ++v) {
    std::uint64_t sum = 0;
    for (Vertex w : g.row(v)) sum += mix(color[w] ^ salt);
    hash[v] = mix(mix(color[v] ^ ~salt) + sum);
}
```

The hashes are then replaced by consecutive integers. They are distributed into 256 buckets by their
leading byte, the buckets are sorted independently, and each vertex looks up its rank. Numbering in
hash order makes the result independent of the number of threads.

## Certifying the result

A hash collision can merge two classes that should be separate. It can never split a class. Any
partition reached is therefore at least as coarse as the correct one, and if it is also stable, it
is the correct one. Stability can be tested exactly by comparing sorted lists of colours, without
hashing:

```cpp
template <Count C>
bool is_stable(const Graph& g, const std::vector<Color>& initial,
               const std::vector<Color>& color,
               std::size_t classes, int threads);
```

The function runs once, at the end. If it fails, refinement restarts with another salt. An early
version of the hash treated a vertex and its neighbours alike and combined them by exclusive or, so
a vertex with a single edge to itself cancelled its own colour. The certificate rejected the result.

## The logic

Let $\mathsf{C}^2$ be first-order logic with only two variables, $x$ and $y$, which may be reused,
and with counting quantifiers $\exists^{\geq m}$. The formula

$$
\exists^{\geq 3} y\, \bigl(E(x,y) \wedge \exists^{\geq 2} x\, E(y,x)\bigr)
$$

says that $x$ has at least three neighbours of degree at least two.

**Theorem** (Immerman and Lander, 1990). Two vertices have the same colour after $k$ rounds if and
only if they satisfy the same $\mathsf{C}^2$ formulas of quantifier depth at most $k$. Two graphs
receive the same number of vertices of each stable colour if and only if they satisfy the same
$\mathsf{C}^2$ sentences.

Cai, Fürer and Immerman extended the correspondence to $k+1$ variables and the $k$-dimensional
algorithm, and proved that no fixed $k$ identifies all graphs.

The smallest graphs that the algorithm confuses have six vertices.

<figure>

![A cycle of length six beside two disjoint triangles](./figures/hexagon-triangles.svg)

<figcaption>Figure 2. In both graphs every vertex has two neighbours, so refinement stops at once with a single colour. No sentence of C² distinguishes them. The existence of a triangle needs a third variable.</figcaption>
</figure>

## Checking the theorem on small graphs

Equivalence in $\mathsf{C}^2$ has a second description, due to Hella, as a game with two pairs of
pebbles. In each move Spoiler lifts one pair. Duplicator answers with a bijection between the two
vertex sets. Spoiler places the pair on some vertex and its image. Duplicator loses when the pebbled
vertices no longer correspond. The graphs are equivalent when Duplicator can play forever.

On small graphs the game can be solved from this definition. Positions are removed until those that
remain are safe, and the existence of a suitable bijection is a bipartite matching problem. The
solver contains no colouring, which makes it an independent check:

| Vertices | Graphs | Distinguished by refinement |
| --- | --- | --- |
| 5 | 34 | 34 |
| 6 | 156 | 152 |
| 7 | 1,044 | 1,022 |
| 8 | 12,346 | 12,095 |

The graphs are counted up to isomorphism. The third column is the number of classes. For all 12,713
pairs of graphs of equal size with at most six vertices, the game and the refinement gave the same
answer. For seven vertices, the game confirmed the 22 pairs that refinement confuses and agreed on
3,000 pairs chosen at random.

## Rounds

The theorem gives the number of rounds a logical meaning. It is the quantifier depth needed to
describe a vertex as well as $\mathsf{C}^2$ can. The depth varies greatly between families.

<figure>

![Number of colours against rounds for a random graph, a random tree and a grid](./figures/refinement-classes.svg)

<figcaption>Figure 3. Number of colours after each round, on 65,536 vertices. The random graph is stable after 3 rounds, the random tree after 9, and the 256 × 256 grid after 127. A cycle, not shown, keeps one colour.</figcaption>
</figure>

In the random graph three rounds give 65,519 colours, nearly one per vertex. In the grid
information enters from the border and advances one step per round. The final 8,256 colours are the
orbits of the symmetries of the square. In the worst case refinement needs $n - 1$ rounds, as Kiefer
and McKay proved.

## Cost

A round costs time proportional to the size of the graph, plus the sorting. The sequential
alternative keeps a list of classes that may still separate others, and visits only their
neighbours. When a class splits, the largest part need not be visited again. This is the algorithm
of Cardon and Crochemore, with a bound of $O((n+m)\log n)$.

<figure>

![Time of the worklist algorithm and of refinement in rounds, on random graphs and on paths](./figures/refinement-time.svg)

<figcaption>Figure 4. Time to the stable colouring, both axes logarithmic. Left, few rounds. Right, n/2 rounds.</figcaption>
</figure>

On the random graph with $2^{20}$ vertices and 4.2 million edges, rounds take 1,526 ms on one thread
and 283 ms on eight. The worklist takes 3,000 ms. Its bound is better, but it follows an irregular
order through memory, and with so few rounds there is little work to avoid.

On a path the order is reversed. With 16,384 vertices there are 8,192 rounds, each of which reads
the whole graph to separate two more vertices. The worklist takes 1.6 ms and the rounds take 2,087 ms
on eight threads. No number of threads corrects this.

<small>Intel Core i7-10870H, 8 cores, GCC 14.3.0, `-O3 -march=native`, OpenMP. Minimum of 2 to 9
repetitions, including the stability check for the version in rounds. The machine was running other
work at the same time, so differences of a few per cent mean nothing.</small>

## Message-passing networks

A message-passing graph neural network computes the state of a vertex from its previous state and an
aggregate of the states of its neighbours. If two vertices have the same colour after $k$ rounds,
they have the same state after $k$ layers, whatever the weights. The proof is an induction on $k$:
equal multisets have equal aggregates.

The same argument applies to whole graphs. A network of this kind, with identical initial features,
assigns the same output to the hexagon and to the two triangles. Morris et al. and Xu et al. proved
the bound in 2019, and that suitable networks attain it. The tests include a network with random
weights and sum aggregation, computed in integer arithmetic modulo $2^{61}-1$ so that equality is
exact. On 300 random graphs it never separated two vertices of the same colour.

## Limits

Colour refinement is not an isomorphism test. It cannot separate two regular
graphs of the same degree and size. The results on small graphs are a check of the implementation, since the theorem
has been known for three decades.

The code is in the [`main` branch](https://github.com/HanielUlises/accelerated-generic-programming/tree/main/finite-model-theory) of this site's repository. The next note,
[Bisimulation and Modal Logic](/essays/bisimulation-and-modal-logic), removes the counting.

## References

- A. Cardon and M. Crochemore, *Partitioning a Graph in O(|A| log₂ |V|)*, Theoretical Computer
  Science 19(1), 1982.
- N. Immerman and E. S. Lander, *Describing Graphs: A First-Order Approach to Graph
  Canonization*, Complexity Theory Retrospective, 1990.
- J.-Y. Cai, M. Fürer and N. Immerman, *An Optimal Lower Bound on the Number of Variables for Graph
  Identification*, Combinatorica 12(4), 1992.
- L. Hella, *Logical Hierarchies in PTIME*, LICS, 1992.
- C. Morris et al., *Weisfeiler and Leman Go Neural: Higher-Order Graph Neural Networks*, AAAI, 2019.
- K. Xu, W. Hu, J. Leskovec and S. Jegelka, *How Powerful Are Graph Neural Networks?*, ICLR, 2019.
- S. Kiefer and B. D. McKay, *The Iteration Number of Colour Refinement*, ICALP, 2020.
