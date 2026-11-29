#include <fmth/generate.hpp>
#include <fmth/modal.hpp>
#include <fmth/small.hpp>

#include <cstdio>
#include <cstdlib>

using namespace fmth;
#define CHECK(...) do { if (!(__VA_ARGS__)) { std::printf("FAILED line %d: %s\n", __LINE__, #__VA_ARGS__); std::exit(1); } } while (0)

namespace {
auto uniform(const Graph& g) { return std::vector<Color>(g.size(), 0); }

// Refinement from the definition: compare pairs of vertices directly.
template <Count C> auto by_definition(const Graph& g, const std::vector<Color>& initial) -> Partition {
    Partition p{initial, 0, {}};
    for (;;) {
        std::vector<std::vector<Color>> key(g.size());
        for (std::size_t v = 0; v < g.size(); ++v) { detail::view<C>(g, p.color, v, key[v]); key[v].push_back(p.color[v]); }
        std::vector<Color> next(g.size());
        std::size_t        classes = 0;
        for (std::size_t v = 0; v < g.size(); ++v) {
            std::size_t u = 0;
            while (key[u] != key[v]) ++u;
            next[v] = u == v ? static_cast<Color>(classes++) : next[u];
        }
        if (classes == p.classes) return p;
        p = {next, classes, {}};
    }
}

// A message-passing network with sum aggregation and random weights, over the
// field of integers mod 2^61-1 so that equality is exact.
auto network(const Graph& g, int layers, std::uint64_t seed) -> std::vector<std::uint64_t> {
    constexpr std::uint64_t  q = (std::uint64_t{1} << 61) - 1;
    std::mt19937_64          rng(seed);
    std::vector<std::uint64_t> h(g.size(), 1);
    auto mul = [](std::uint64_t a, std::uint64_t b) { return static_cast<std::uint64_t>(static_cast<unsigned __int128>(a) * b % q); };
    for (int l = 0; l < layers; ++l) {
        const std::uint64_t a = rng() % q, b = rng() % q, c = rng() % q;
        auto next = h;
        for (std::size_t v = 0; v < g.size(); ++v) {
            std::uint64_t sum = 0;
            for (Vertex w : g.row(v)) sum = (sum + h[w]) % q;
            const std::uint64_t x = (mul(a, h[v]) + mul(b, sum) + c) % q;
            next[v] = mul(mul(x, x), x); // the nonlinearity
        }
        h = next;
    }
    return h;
}
} // namespace

int main() {
    std::mt19937_64 rng(1);
    // 1. Three algorithms, one answer.
    for (int t = 0; t < 1500; ++t) {
        const std::size_t n = 1 + rng() % 24;
        const Graph g = t % 3 == 0 ? random_tree(n, rng()) : random_graph(n, 1 + rng() % 4, rng());
        const auto want = by_definition<Count::yes>(g, uniform(g));
        for (int threads : {1, 3}) CHECK(same_partition(refine<Count::yes>(g, uniform(g), threads), want));
        CHECK(same_partition(refine_worklist(g), want));
        // directed, labelled, and as sets
        Edges e;
        for (std::size_t i = 0; i < n * 2; ++i) e.emplace_back(rng() % n, rng() % n);
        const Graph d = make_graph(n, e);
        std::vector<Color> label(n);
        for (auto& l : label) l = rng() % 2;
        const auto p = refine<Count::no>(d, label, 2);
        CHECK(same_partition(p, by_definition<Count::no>(d, label)));
        CHECK(refine<Count::yes>(d, label, 2).classes >= p.classes);

        // 2. Hennessy-Milner, constructively: every class has a formula true at
        // exactly its members, at every depth.
        for (std::size_t k = 0; k < p.history.size() && t < 400; ++k) {
            const auto pk = refine<Count::no>(d, label, 1, k);
            Formulas f;
            const auto chi   = characteristic(d, label, k, f);
            const auto truth = check(d, label, f, 1);
            for (std::size_t c = 0; c < pk.classes; ++c)
                for (std::size_t v = 0; v < n; ++v) CHECK(truth[chi[c]].test(v) == (pk.color[v] == c));
        }
        // 3. A modal formula cannot tell a state from its class in the quotient.
        const Graph q = quotient(d, p);
        std::vector<Color> qlabel(p.classes);
        for (std::size_t v = 0; v < n; ++v) qlabel[p.color[v]] = label[v];
        Formulas f;
        f.label(0); f.label(1);
        for (int i = 0; i < 40; ++i) {
            const std::size_t a = rng() % f.node.size(), b = rng() % f.node.size();
            switch (rng() % 3) { case 0: f.negate(a); break; case 1: f.both(a, b); break; default: f.diamond(a); }
        }
        const auto big = check(d, label, f, 2), small = check(q, qlabel, f, 1);
        for (std::size_t i = 0; i < f.node.size(); ++i)
            for (std::size_t v = 0; v < n; ++v) CHECK(big[i].test(v) == small[i].test(p.color[v]));
    }
    std::puts("refinement, characteristic formulas, quotient: ok");

    // 4. Larger graphs, where buckets and threads matter.
    for (const Graph& g : {random_graph(60000, 5, 3), grid(90), random_tree(50000, 4), path(3000), cycles(2, 5000)}) {
        const auto p = refine<Count::yes>(g, uniform(g), 8);
        CHECK(same_partition(p, refine_worklist(g)));
        CHECK(p.color == refine<Count::yes>(g, uniform(g), 1).color); // independent of thread count
    }
    // Isolated loops with different labels see only themselves. An earlier hash
    // merged them, and the certificate is what caught it.
    const Graph loops = make_graph(3, {{0, 0}, {1, 1}, {2, 2}});
    CHECK(refine<Count::no>(loops, {0, 1, 1}).classes == 2);
    // The certificate rejects a partition that is too coarse, or not stable.
    const Graph line = path(5);
    CHECK(!is_stable<Count::yes>(line, uniform(line), uniform(line), 1));
    CHECK(is_stable<Count::no>(line, uniform(line), uniform(line), 1)); // everyone has a neighbour: bisimilar
    std::puts("large graphs, certificate: ok");

    // 5. Networks never separate what 1-WL does not.
    for (int t = 0; t < 300; ++t) {
        const Graph g = random_graph(2 + rng() % 30, 1 + rng() % 4, rng());
        const auto  p = refine<Count::yes>(g, uniform(g), 1);
        const auto  h = network(g, 6, rng());
        for (std::size_t v = 0; v < g.size(); ++v) for (std::size_t w = 0; w < v; ++w) if (p.color[v] == p.color[w]) CHECK(h[v] == h[w]);
    }
    const auto hexagon = network(cycles(1, 6), 8, 5), triangles = network(cycles(2, 3), 8, 5);
    CHECK(hexagon == triangles);
    std::puts("message passing: ok");

    // 6. The theorem of Cai, Fuerer and Immerman, exhaustively on small graphs.
    const auto level = all_graphs(7);
    const std::size_t known[] = {0, 1, 2, 4, 11, 34, 156, 1044};
    for (int n = 1; n <= 7; ++n) CHECK(level[n].size() == known[n]);
    std::size_t pairs = 0, equivalent = 0;
    for (int n = 1; n <= 6; ++n) {
        const auto& gs  = level[n];
        const auto  sig = wl_signatures(gs);
        std::atomic<bool> agree = true;
#pragma omp parallel for schedule(dynamic) reduction(+ : pairs, equivalent) num_threads(8)
        for (std::size_t i = 0; i < gs.size(); ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                const bool game = c2_equivalent(gs[i], gs[j]);
                if (game != (sig[i] == sig[j])) agree = false;
                if (i != j) { ++pairs; equivalent += game ? 1 : 0; }
            }
        CHECK(agree);
    }
    std::printf("C2 game = 1-WL on all %zu pairs of non-isomorphic graphs with at most 6 vertices; %zu equivalent\n", pairs, equivalent);
    // Seven vertices: every pair 1-WL confuses, and random others.
    const auto sig = wl_signatures(level[7]);
    std::size_t confused = 0;
    for (std::size_t i = 0; i < sig.size(); ++i) for (std::size_t j = 0; j < i; ++j) if (sig[i] == sig[j]) { ++confused; CHECK(c2_equivalent(level[7][i], level[7][j])); }
    for (int t = 0; t < 3000; ++t) { const std::size_t i = rng() % sig.size(), j = rng() % sig.size(); CHECK(c2_equivalent(level[7][i], level[7][j]) == (sig[i] == sig[j])); }
    std::printf("7 vertices: %zu confused pairs, all confirmed by the game\n", confused);
}
