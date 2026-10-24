// Input families for the tests and the measurements.
#ifndef FMTH_GENERATE_HPP
#define FMTH_GENERATE_HPP

#include <fmth/refine.hpp>

#include <random>
#include <unordered_map>

namespace fmth {

using Edges = std::vector<std::pair<Vertex, Vertex>>;

inline void link(Edges& e, std::size_t a, std::size_t b) {
    e.emplace_back(static_cast<Vertex>(a), static_cast<Vertex>(b));
    e.emplace_back(static_cast<Vertex>(b), static_cast<Vertex>(a));
}
/** n vertices, n*degree/2 uniformly chosen edges, loops dropped. */
inline auto random_graph(std::size_t n, std::size_t degree, std::uint64_t seed) -> Graph {
    std::mt19937_64 rng(seed);
    Edges           e;
    for (std::size_t i = 0; i < n * degree / 2; ++i) {
        const std::size_t a = rng() % n, b = rng() % n;
        if (a != b) link(e, a, b);
    }
    return make_graph(n, e);
}
inline auto path(std::size_t n) -> Graph {
    Edges e;
    for (std::size_t i = 0; i + 1 < n; ++i) link(e, i, i + 1);
    return make_graph(n, e);
}
inline auto cycles(std::size_t count, std::size_t length) -> Graph {
    Edges e;
    for (std::size_t c = 0; c < count; ++c)
        for (std::size_t i = 0; i < length; ++i) link(e, c * length + i, c * length + (i + 1) % length);
    return make_graph(count * length, e);
}
inline auto grid(std::size_t side) -> Graph {
    Edges e;
    for (std::size_t i = 0; i < side; ++i)
        for (std::size_t j = 0; j < side; ++j) {
            if (i + 1 < side) link(e, i * side + j, (i + 1) * side + j);
            if (j + 1 < side) link(e, i * side + j, i * side + j + 1);
        }
    return make_graph(side * side, e);
}
inline auto random_tree(std::size_t n, std::uint64_t seed) -> Graph {
    std::mt19937_64 rng(seed);
    Edges           e;
    for (std::size_t i = 1; i < n; ++i) link(e, i, rng() % i);
    return make_graph(n, e);
}

struct Structure {
    Graph              graph;
    std::vector<Color> label;
};
/** k identical processes sharing one lock. Each is idle, waiting or in its
 * critical section; one step moves one process. The label records only whether
 * somebody waits (bit 0) and whether the lock is held (bit 1). */
inline auto mutual_exclusion(int k) -> Structure {
    // State: which processes wait, and who holds the lock (k for nobody).
    std::unordered_map<std::uint64_t, Vertex> id;
    std::vector<std::uint64_t>                state{static_cast<std::uint64_t>(k) << 32};
    id.emplace(state[0], 0);
    Structure s;
    auto      go = [&](std::uint64_t waiting, int holder) {
        const std::uint64_t key         = waiting | static_cast<std::uint64_t>(holder) << 32;
        const auto          [it, fresh] = id.try_emplace(key, static_cast<Vertex>(state.size()));
        if (fresh) state.push_back(key);
        s.graph.target.push_back(it->second);
    };
    for (std::size_t v = 0; v < state.size(); ++v) {
        const std::uint64_t waiting = state[v] & 0xffffffffU;
        const int           holder  = static_cast<int>(state[v] >> 32);
        s.label.push_back((waiting != 0 ? 1U : 0U) | (holder != k ? 2U : 0U));
        for (int i = 0; i < k; ++i) {
            const std::uint64_t bit = std::uint64_t{1} << i;
            if (holder == i) go(waiting, k);                                       // release
            else if ((waiting & bit) == 0) go(waiting | bit, holder);              // request
            else if (holder == k) go(waiting & ~bit, i);                           // enter
        }
        s.graph.offset.push_back(s.graph.target.size());
    }
    return s;
}

} // namespace fmth
#endif
