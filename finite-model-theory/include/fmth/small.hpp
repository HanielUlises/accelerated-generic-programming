// Small graphs as bit matrices: exhaustive enumeration, and the two-pebble
// bijective game that characterises C^2.
#ifndef FMTH_SMALL_HPP
#define FMTH_SMALL_HPP

#include <fmth/refine.hpp>

#include <array>
#include <bit>
#include <map>

namespace fmth {

struct Small {
    int                          n = 0;
    std::array<std::uint16_t, 9> row{};
    auto edge(int a, int b) const -> bool { return (row[a] >> b & 1U) != 0; }
};

/** Append undirected small graphs side by side into one large graph. */
inline auto disjoint_union(const std::vector<Small>& gs) -> Graph {
    Graph       g;
    std::size_t base = 0;
    for (const auto& s : gs) {
        for (int a = 0; a < s.n; ++a) {
            for (int b = 0; b < s.n; ++b) if (s.edge(a, b)) g.target.push_back(static_cast<Vertex>(base + b));
            g.offset.push_back(g.target.size());
        }
        base += static_cast<std::size_t>(s.n);
    }
    return g;
}

/** For each graph, the sorted colours of its vertices under a joint
 * refinement. Two graphs are 1-WL equivalent when these agree. */
inline auto wl_signatures(const std::vector<Small>& gs) -> std::vector<std::vector<Color>> {
    const Graph                     g = disjoint_union(gs);
    const Partition                 p = refine<Count::yes>(g, std::vector<Color>(g.size(), 0));
    std::vector<std::vector<Color>> out;
    std::size_t                     at = 0;
    for (const auto& s : gs) {
        out.emplace_back(p.color.begin() + static_cast<std::ptrdiff_t>(at),
                         p.color.begin() + static_cast<std::ptrdiff_t>(at + s.n));
        std::sort(out.back().begin(), out.back().end());
        at += static_cast<std::size_t>(s.n);
    }
    return out;
}

inline auto isomorphic(const Small& a, const Small& b, const std::vector<std::uint64_t>& ca,
                       const std::vector<std::uint64_t>& cb, std::array<int, 9>& to, unsigned used, int i) -> bool {
    if (i == a.n || i == 9) return true;
    for (int j = 0; j < b.n; ++j) {
        if ((used >> j & 1U) != 0 || ca[i] != cb[j]) continue;
        bool ok = true;
        for (int k = 0; k < i && ok; ++k) ok = a.edge(i, k) == b.edge(j, to[k]);
        if (!ok) continue;
        to[i] = j;
        if (isomorphic(a, b, ca, cb, to, used | 1U << j, i + 1)) return true;
    }
    return false;
}

/** All graphs on 1..n vertices up to isomorphism, by adding a vertex in every
 * possible way and discarding repeats. */
inline auto all_graphs(int n) -> std::vector<std::vector<Small>> {
    auto invariant = [](const Small& g) { // isomorphism-invariant vertex labels
        std::vector<std::uint64_t> c(g.n, 1), d(g.n);
        for (int r = 0; r < 4; ++r) {
            for (int a = 0; a < g.n; ++a) {
                d[a] = detail::mix(c[a]);
                for (int b = 0; b < g.n; ++b) if (g.edge(a, b)) d[a] += detail::mix(c[b] ^ 77U);
            }
            c = d;
        }
        return c;
    };
    std::vector<std::vector<Small>> level{{}, {Small{1, {}}}};
    for (int k = 2; k <= n; ++k) {
        struct Entry { Small g; std::vector<std::uint64_t> c; };
        std::map<std::vector<std::uint64_t>, std::vector<Entry>> found;
        std::vector<Small>                                       out;
        for (const Small& base : level.back()) {
            for (unsigned mask = 0; mask < 1U << (k - 1); ++mask) {
                Small g    = base;
                g.n        = k;
                g.row[k - 1] = static_cast<std::uint16_t>(mask);
                for (int a = 0; a < k - 1; ++a) if ((mask >> a & 1U) != 0) g.row[a] |= static_cast<std::uint16_t>(1U << (k - 1));
                auto c   = invariant(g);
                auto key = c;
                std::sort(key.begin(), key.end());
                auto& same = found[key];
                std::array<int, 9> to{};
                if (std::none_of(same.begin(), same.end(), [&](const Entry& e) { return isomorphic(g, e.g, c, e.c, to, 0, 0); })) {
                    same.push_back({g, c});
                    out.push_back(g);
                }
            }
        }
        level.push_back(std::move(out));
    }
    return level;
}

/** Can every row be matched to a distinct column? `allowed[i]` is a mask. */
inline auto perfect_matching(const std::array<unsigned, 9>& allowed, int n) -> bool {
    std::array<int, 9> owner;
    owner.fill(-1);
    auto place = [&](auto&& self, int i, unsigned& visited) -> bool {
        for (unsigned free = allowed[i] & ~visited; free != 0; free = allowed[i] & ~visited) {
            const int j = std::countr_zero(free);
            visited |= 1U << j;
            if (owner[j] < 0 || self(self, owner[j], visited)) { owner[j] = i; return true; }
        }
        return false;
    };
    for (int i = 0; i < n; ++i) {
        unsigned visited = 0;
        if (!place(place, i, visited)) return false;
    }
    return true;
}

/** Hella's bijective game with two pebble pairs. Duplicator wins exactly when
 * the graphs agree on every sentence of C^2. Solved from the definition, as a
 * greatest fixed point over positions, without any vertex colouring. */
inline auto c2_equivalent(const Small& g, const Small& h) -> bool {
    if (g.n != h.n) return false;
    const int n = g.n;
    // safe[a][b][c] has bit d set while Duplicator survives at pebbles a->b, c->d.
    std::array<std::array<std::array<unsigned, 9>, 9>, 9> safe{};
    for (int a = 0; a < n; ++a)
        for (int b = 0; b < n; ++b)
            for (int c = 0; c < n; ++c)
                for (int d = 0; d < n; ++d)
                    if ((a == c) == (b == d) && g.edge(a, c) == h.edge(b, d)) safe[a][b][c] |= 1U << d;
    // From a single pebble a->b, some bijection must keep every reply safe.
    auto holds = [&](int a, int b) { return perfect_matching(safe[a][b], n); };
    for (bool changed = true; changed;) {
        changed = false;
        std::array<unsigned, 9> single{};
        for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) if (holds(a, b)) single[a] |= 1U << b;
        for (int a = 0; a < n; ++a)
            for (int b = 0; b < n; ++b)
                for (int c = 0; c < n; ++c) {
                    // Spoiler may lift either pebble, leaving the other.
                    const unsigned keep = (single[a] >> b & 1U) != 0 ? safe[a][b][c] & single[c] : 0U;
                    if (keep != safe[a][b][c]) { safe[a][b][c] = keep; changed = true; }
                }
    }
    std::array<unsigned, 9> start{};
    for (int a = 0; a < n; ++a) for (int b = 0; b < n; ++b) if (holds(a, b)) start[a] |= 1U << b;
    return perfect_matching(start, n);
}

} // namespace fmth
#endif
