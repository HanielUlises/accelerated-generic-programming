// Partition refinement on a graph, in rounds.
//
// Every vertex starts with a colour. A round gives two vertices the same new
// colour when they had the same old one and see the same neighbour colours.
// What "the same" means is the only parameter:
//
//   Count::yes  neighbours as a multiset. Colour refinement, 1-WL, and
//               equivalence in C^2 (first-order logic, two variables, counting).
//   Count::no   neighbours as a set. Bisimulation, and modal logic.
//
// Each round hashes, so a collision could merge classes that differ. It can
// never split a class that should stay whole. A stable partition that passes
// the exact check in is_stable is therefore the right one, and refine() returns
// nothing else.
#ifndef FMTH_REFINE_HPP
#define FMTH_REFINE_HPP

#include <algorithm>
#include <atomic>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <omp.h>

namespace fmth {

using Vertex = std::uint32_t;
using Color  = std::uint32_t;

/** Adjacency in compressed sparse rows. */
struct Graph {
    std::vector<std::uint64_t> offset{0};
    std::vector<Vertex>        target;

    auto size() const -> std::size_t { return offset.size() - 1; }
    auto row(std::size_t v) const -> std::span<const Vertex> {
        return {target.data() + offset[v], target.data() + offset[v + 1]};
    }
};

/** Build from directed edges. Pass both directions for an undirected graph. */
inline auto make_graph(std::size_t n, const std::vector<std::pair<Vertex, Vertex>>& edges) -> Graph {
    Graph g;
    g.offset.assign(n + 1, 0);
    for (const auto& e : edges) ++g.offset[e.first + 1];
    std::partial_sum(g.offset.begin(), g.offset.end(), g.offset.begin());
    g.target.resize(edges.size());
    auto next = g.offset;
    for (const auto& e : edges) g.target[next[e.first]++] = e.second;
    return g;
}

enum class Count { no, yes };

struct Partition {
    std::vector<Color>       color;   // dense, 0 .. classes-1
    std::size_t              classes = 0;
    std::vector<std::size_t> history; // number of classes after 0, 1, 2, ... rounds
};

namespace detail {

inline auto mix(std::uint64_t x) -> std::uint64_t { // splitmix64 finaliser
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

/** Replace hashes by dense colours, numbered in hash order so that the result
 * does not depend on the number of threads. Returns the number of colours. */
inline auto densify(const std::vector<std::uint64_t>& hash, std::vector<Color>& color, int threads) -> std::size_t {
    constexpr int      bits    = 8;
    constexpr int      buckets = 1 << bits;
    const std::int64_t n       = static_cast<std::int64_t>(hash.size());

    std::vector<std::size_t>   count(static_cast<std::size_t>(threads) * buckets, 0);
    std::vector<std::uint64_t> sorted(hash.size());
    std::vector<std::size_t>   begin(buckets + 1, 0);
    std::vector<std::size_t>   distinct(buckets + 1, 0);

#pragma omp parallel num_threads(threads)
    {
        const auto t     = static_cast<std::size_t>(omp_get_thread_num());
        auto*      local = &count[t * buckets];
#pragma omp for schedule(static)
        for (std::int64_t v = 0; v < n; ++v) ++local[hash[v] >> (64 - bits)];
#pragma omp single
        {
            std::size_t at = 0;
            for (int b = 0; b < buckets; ++b) {
                begin[b] = at;
                for (int s = 0; s < threads; ++s) at += std::exchange(count[static_cast<std::size_t>(s) * buckets + b], at);
            }
            begin[buckets] = at;
        }
#pragma omp for schedule(static)
        for (std::int64_t v = 0; v < n; ++v) sorted[local[hash[v] >> (64 - bits)]++] = hash[v];
#pragma omp for schedule(dynamic, 1)
        for (int b = 0; b < buckets; ++b) {
            const auto first = sorted.begin() + static_cast<std::ptrdiff_t>(begin[b]);
            const auto last  = sorted.begin() + static_cast<std::ptrdiff_t>(begin[b + 1]);
            std::sort(first, last);
            distinct[b + 1] = static_cast<std::size_t>(std::unique(first, last) - first);
        }
#pragma omp single
        std::partial_sum(distinct.begin(), distinct.end(), distinct.begin());
#pragma omp for schedule(static)
        for (std::int64_t v = 0; v < n; ++v) {
            const auto b     = hash[v] >> (64 - bits);
            const auto first = sorted.begin() + static_cast<std::ptrdiff_t>(begin[b]);
            const auto last  = first + static_cast<std::ptrdiff_t>(distinct[b + 1] - distinct[b]);
            color[v]         = static_cast<Color>(distinct[b] + static_cast<std::size_t>(std::lower_bound(first, last, hash[v]) - first));
        }
    }
    return distinct[buckets];
}

/** The colours seen from v: sorted, and without repeats unless they count. */
template <Count C>
void view(const Graph& g, const std::vector<Color>& color, std::size_t v, std::vector<Color>& out) {
    out.clear();
    for (Vertex w : g.row(v)) out.push_back(color[w]);
    std::sort(out.begin(), out.end());
    if constexpr (C == Count::no) out.erase(std::unique(out.begin(), out.end()), out.end());
}

} // namespace detail

/** Exact test, without hashing: do vertices of one colour agree on their
 * initial colour and on the neighbour colours they see? */
template <Count C>
auto is_stable(const Graph& g, const std::vector<Color>& initial, const std::vector<Color>& color, std::size_t classes,
               int threads = omp_get_max_threads()) -> bool {
    const std::int64_t  n = static_cast<std::int64_t>(g.size());
    std::vector<Vertex> member(classes);
    for (std::int64_t v = 0; v < n; ++v) member[color[v]] = static_cast<Vertex>(v);
    std::vector<std::vector<Color>> expected(classes);
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1024)
    for (std::int64_t c = 0; c < static_cast<std::int64_t>(classes); ++c) detail::view<C>(g, color, member[c], expected[c]);

    std::atomic<bool> ok = true;
#pragma omp parallel num_threads(threads)
    {
        std::vector<Color> seen;
#pragma omp for schedule(dynamic, 1024)
        for (std::int64_t v = 0; v < n; ++v) {
            if (!ok.load(std::memory_order_relaxed)) continue;
            detail::view<C>(g, color, static_cast<std::size_t>(v), seen);
            if (seen != expected[color[v]] || initial[v] != initial[member[color[v]]]) ok = false;
        }
    }
    return ok;
}

/** One round. `hash` is scratch space. Returns the new number of colours. */
template <Count C>
auto refine_round(const Graph& g, std::vector<Color>& color, std::vector<std::uint64_t>& hash, std::uint64_t salt,
                  int threads) -> std::size_t {
    const std::int64_t n = static_cast<std::int64_t>(g.size());
#pragma omp parallel num_threads(threads)
    {
        std::vector<Color> seen;
#pragma omp for schedule(dynamic, 1024)
        for (std::int64_t v = 0; v < n; ++v) {
            std::uint64_t sum = 0;
            if constexpr (C == Count::yes) {
                for (Vertex w : g.row(v)) sum += detail::mix(color[w] ^ salt); // order-free, keeps multiplicity
            } else {
                detail::view<C>(g, color, static_cast<std::size_t>(v), seen);
                for (Color c : seen) sum += detail::mix(c ^ salt);
            }
            // The vertex's own colour must be hashed differently from its
            // neighbours' colours, or a vertex that sees only its own colour
            // would cancel it.
            hash[v] = detail::mix(detail::mix(color[v] ^ ~salt) + sum);
        }
    }
    return detail::densify(hash, color, threads);
}

/** The coarsest stable partition refining `initial`. With max_rounds set, stops
 * there and skips the stability check. */
template <Count C>
auto refine(const Graph& g, const std::vector<Color>& initial, int threads = omp_get_max_threads(),
            std::size_t max_rounds = static_cast<std::size_t>(-1)) -> Partition {
    for (std::uint64_t attempt = 0; attempt < 4; ++attempt) {
        const std::uint64_t        salt = detail::mix(attempt) << 32; // colours occupy the low half
        std::vector<std::uint64_t> hash(g.size());
        Partition                  p;
        p.color.resize(g.size());
        for (std::size_t v = 0; v < g.size(); ++v) hash[v] = detail::mix(initial[v] ^ salt);
        p.classes = detail::densify(hash, p.color, threads);
        p.history.push_back(p.classes);
        bool stable = false;
        while (!stable && p.history.size() <= max_rounds) {
            const std::size_t next = refine_round<C>(g, p.color, hash, salt, threads);
            stable                 = next == p.classes;
            p.classes              = next;
            if (!stable) p.history.push_back(next);
        }
        if (!stable || is_stable<C>(g, initial, p.color, p.classes, threads)) return p;
    }
    throw std::runtime_error("refine: hash collisions in every attempt");
}

/** Colour refinement by splitters, sequential, O((n + m) log n), no hashing.
 * The graph must be symmetric. After Cardon-Crochemore and Hopcroft. */
inline auto refine_worklist(const Graph& g) -> Partition {
    const std::size_t        n = g.size();
    std::vector<Vertex>      order(n);
    std::vector<std::size_t> pos(n), first{0}, length{n}, hits{0};
    std::vector<Color>       color(n, 0);
    std::vector<std::uint32_t> degree(n, 0);
    std::vector<Color>         work{0}, touched_classes;
    std::vector<char>          queued{1};
    std::vector<Vertex>        touched, splitter;
    std::iota(order.begin(), order.end(), 0U);
    std::iota(pos.begin(), pos.end(), std::size_t{0});

    while (!work.empty() && n != 0) {
        const Color s = work.back();
        work.pop_back();
        queued[s] = 0;
        splitter.assign(order.begin() + static_cast<std::ptrdiff_t>(first[s]),
                        order.begin() + static_cast<std::ptrdiff_t>(first[s] + length[s]));
        for (Vertex v : splitter) {
            for (Vertex w : g.row(v)) {
                if (degree[w]++ != 0) continue;
                touched.push_back(w);
                // Collect touched members at the end of their class.
                const Color c = color[w];
                if (hits[c]++ == 0) touched_classes.push_back(c);
                const std::size_t to = first[c] + length[c] - hits[c];
                const Vertex      x  = order[to];
                std::swap(order[pos[w]], order[to]);
                std::swap(pos[w], pos[x]);
            }
        }
        for (Color c : touched_classes) {
            const std::size_t end   = first[c] + length[c];
            const std::size_t begin = end - std::exchange(hits[c], 0);
            std::sort(order.begin() + static_cast<std::ptrdiff_t>(begin), order.begin() + static_cast<std::ptrdiff_t>(end),
                      [&](Vertex a, Vertex b) { return degree[a] < degree[b]; });
            for (std::size_t i = begin; i < end; ++i) pos[order[i]] = i;

            std::vector<std::pair<std::size_t, std::size_t>> parts; // first, length
            if (begin != first[c]) parts.emplace_back(first[c], begin - first[c]);
            for (std::size_t i = begin; i < end;) {
                std::size_t j = i;
                while (j < end && degree[order[j]] == degree[order[i]]) ++j;
                parts.emplace_back(i, j - i);
                i = j;
            }
            if (parts.size() == 1) continue;
            // The largest part keeps the old colour. It needs no visit of its
            // own unless the old class was still waiting for one.
            std::swap(parts[0], *std::max_element(parts.begin(), parts.end(),
                                                  [](const auto& a, const auto& b) { return a.second < b.second; }));
            first[c]  = parts[0].first;
            length[c] = parts[0].second;
            for (std::size_t k = 1; k < parts.size(); ++k) {
                const auto fresh = static_cast<Color>(first.size());
                first.push_back(parts[k].first);
                length.push_back(parts[k].second);
                hits.push_back(0);
                queued.push_back(1);
                work.push_back(fresh);
                for (std::size_t i = 0; i < parts[k].second; ++i) color[order[parts[k].first + i]] = fresh;
            }
        }
        for (Vertex w : touched) degree[w] = 0;
        touched.clear();
        touched_classes.clear();
    }
    return Partition{std::move(color), n == 0 ? 0 : first.size(), {}};
}

/** Do two partitions of the same vertices have the same classes? */
inline auto same_partition(const Partition& a, const Partition& b) -> bool {
    if (a.classes != b.classes || a.color.size() != b.color.size()) return false;
    std::vector<Color> to(a.classes, static_cast<Color>(-1));
    for (std::size_t v = 0; v < a.color.size(); ++v) {
        Color& c = to[a.color[v]];
        if (c == static_cast<Color>(-1)) c = b.color[v];
        if (c != b.color[v]) return false;
    }
    return true; // a refines b, and the counts agree
}

} // namespace fmth
#endif
