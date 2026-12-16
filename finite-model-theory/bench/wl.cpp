// Measurements for colour refinement. Prints CSV.
//   bench_wl rounds   classes after each round, for several families
//   bench_wl time     time against size, rounds (1 and 8 threads) and worklist
//   bench_wl small    how many small graphs 1-WL tells apart
#include <fmth/generate.hpp>
#include <fmth/small.hpp>

#include <chrono>
#include <cstdio>
#include <cstring>
#include <set>

using namespace fmth;
namespace {
template <class F> auto best_ms(int reps, F&& f) -> double {
    double best = 1e300;
    for (int r = 0; r < reps; ++r) {
        const auto t0 = std::chrono::steady_clock::now();
        f();
        best = std::min(best, std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count());
    }
    return best;
}
} // namespace
int main(int argc, char** argv) {
    const char* what = argc > 1 ? argv[1] : "";
    auto        zero = [](const Graph& g) { return std::vector<Color>(g.size(), 0); };
    if (std::strcmp(what, "rounds") == 0) {
        std::puts("family,n,round,classes");
        const std::size_t n = 65536;
        const std::pair<const char*, Graph> family[] = {
            {"random", random_graph(n, 8, 1)}, {"tree", random_tree(n, 2)}, {"grid", grid(256)}, {"cycle", cycles(1, n)}};
        for (const auto& [name, g] : family) {
            const auto p = refine<Count::yes>(g, zero(g), 8);
            for (std::size_t r = 0; r < p.history.size(); ++r) std::printf("%s,%zu,%zu,%zu\n", name, n, r, p.history[r]);
        }
    } else if (std::strcmp(what, "time") == 0) {
        std::puts("family,n,edges,rounds,worklist_ms,rounds1_ms,rounds8_ms");
        auto row = [&](const char* name, const Graph& g, int reps) {
            Partition p;
            const double w  = best_ms(reps, [&] { p = refine_worklist(g); });
            const double r1 = best_ms(reps, [&] { p = refine<Count::yes>(g, zero(g), 1); });
            const double r8 = best_ms(reps, [&] { p = refine<Count::yes>(g, zero(g), 8); });
            std::printf("%s,%zu,%zu,%zu,%.3f,%.3f,%.3f\n", name, g.size(), g.target.size() / 2, p.history.size(), w, r1, r8);
            std::fflush(stdout);
        };
        for (int e = 12; e <= 20; e += 2) row("random", random_graph(std::size_t{1} << e, 8, 1), e < 18 ? 9 : 4);
        for (int e = 8; e <= 14; e += 2) row("path", path(std::size_t{1} << e), e < 13 ? 5 : 2);
    } else {
        std::puts("n,graphs,wl_classes");
        const auto level = all_graphs(8);
        for (int n = 1; n <= 8; ++n) {
            const auto s = wl_signatures(level[n]);
            std::printf("%d,%zu,%zu\n", n, s.size(), std::set(s.begin(), s.end()).size());
        }
    }
}
