// Measurements for bisimulation and modal logic. Prints CSV.
//   bench_modal depth   modal depth needed to define a property, exhaustively
//                       over all pointed labelled digraphs with n states
//   bench_modal check   model checking on a system and on its quotient
#include <fmth/generate.hpp>
#include <fmth/modal.hpp>

#include <bit>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <functional>

using namespace fmth;
namespace {
auto now() { return std::chrono::steady_clock::now(); }
auto ms(auto a, auto b) { return std::chrono::duration<double, std::milli>(b - a).count(); }

struct View { // a structure with at most 4 states: rows of the edge relation, and the set P
    int      n;
    unsigned row[4];
    unsigned p;
};
struct Property { const char* name; std::function<bool(const View&, int)> holds; };

auto reachable(const View& s, int x) -> unsigned {
    unsigned seen = 1U << x;
    for (int i = 0; i < s.n; ++i) for (int v = 0; v < s.n; ++v) if ((seen >> v & 1U) != 0) seen |= s.row[v];
    return seen;
}
const Property properties[] = {
    {"some_successor_in_P", [](const View& s, int x) { return (s.row[x] & s.p) != 0; }},
    {"every_successor_has_successor_in_P", [](const View& s, int x) {
         for (int y = 0; y < s.n; ++y) if ((s.row[x] >> y & 1U) != 0 && (s.row[y] & s.p) == 0) return false;
         return true; }},
    {"P_reachable", [](const View& s, int x) { return (reachable(s, x) & s.p) != 0; }},
    {"loop", [](const View& s, int x) { return (s.row[x] >> x & 1U) != 0; }},
    {"two_successors", [](const View& s, int x) { return std::popcount(s.row[x]) >= 2; }},
    {"triangle", [](const View& s, int x) {
         for (int y = 0; y < s.n; ++y) for (int z = 0; z < s.n; ++z)
             if (((s.row[x] >> y) & (s.row[y] >> z) & (s.row[z] >> x) & 1U) != 0) return true;
         return false; }},
    {"some_predecessor", [](const View& s, int x) {
         for (int y = 0; y < s.n; ++y) if ((s.row[y] >> x & 1U) != 0) return true;
         return false; }},
};
} // namespace

int main(int argc, char** argv) {
    if (argc > 1 && std::strcmp(argv[1], "depth") == 0) {
        // The disjoint union of every structure with exactly n states, for all
        // sizes up to N, is one graph. Refining it once decides bisimilarity
        // between any two states of any two structures.
        std::puts("max_states,structures,states,classes,property,invariant,depth");
        for (int N = 1; N <= 4; ++N) {
            Graph              g;
            std::vector<Color> label;
            std::vector<View>  all;
            for (int n = 1; n <= N; ++n)
                for (unsigned p = 0; p < 1U << n; ++p)
                    for (unsigned e = 0; e < 1U << (n * n); ++e) {
                        View       s{n, {}, p};
                        const auto base = static_cast<Vertex>(g.size());
                        for (int v = 0; v < n; ++v) {
                            s.row[v] = e >> (v * n) & ((1U << n) - 1);
                            for (int w = 0; w < n; ++w) if ((s.row[v] >> w & 1U) != 0) g.target.push_back(base + static_cast<Vertex>(w));
                            g.offset.push_back(g.target.size());
                            label.push_back(p >> v & 1U);
                        }
                        all.push_back(s);
                    }
            const Partition full = refine<Count::no>(g, label, 8);
            std::vector<Partition> at;
            for (std::size_t k = 0; k < full.history.size(); ++k) at.push_back(refine<Count::no>(g, label, 8, k));
            for (const auto& q : properties) {
                std::vector<char> truth;
                for (const View& s : all) for (int x = 0; x < s.n; ++x) truth.push_back(q.holds(s, x));
                int depth = -1;
                for (std::size_t k = 0; k < at.size() && depth < 0; ++k) {
                    std::vector<char> value(at[k].classes, 2);
                    bool              pure = true;
                    for (std::size_t v = 0; v < truth.size() && pure; ++v) {
                        char& c = value[at[k].color[v]];
                        if (c == 2) c = truth[v];
                        pure = c == truth[v];
                    }
                    if (pure) depth = static_cast<int>(k);
                }
                std::printf("%d,%zu,%zu,%zu,%s,%d,%d\n", N, all.size(), g.size(), full.classes, q.name, depth >= 0, depth);
            }
        }
    } else {
        std::puts("processes,states,edges,classes,rounds,refine_ms,check_full_ms,check_quotient_ms");
        for (int k = 4; k <= 18; k += 2) {
            const Structure s = mutual_exclusion(k);
            // "Whoever waits, the lock can still be taken within d steps", nested.
            Formulas          f;
            const std::size_t waiting = f.both(f.negate(f.label(0)), f.negate(f.label(2)));
            const std::size_t held    = f.negate(f.both(f.negate(f.label(2)), f.negate(f.label(3))));
            std::size_t       x       = held;
            for (int d = 0; d < 20; ++d) x = f.negate(f.both(f.negate(held), f.negate(f.diamond(f.both(waiting, x)))));
            double    refine_ms = 1e300, full = 1e300, small = 1e300;
            Partition p;
            for (int r = 0; r < (k < 16 ? 7 : 3); ++r) {
                const auto t0 = now();
                p             = refine<Count::no>(s.graph, s.label, 8);
                const auto t1 = now();
                const auto a  = check(s.graph, s.label, f, 8);
                const auto t2 = now();
                const Graph        q = quotient(s.graph, p);
                std::vector<Color> ql(p.classes);
                for (std::size_t v = 0; v < s.graph.size(); ++v) ql[p.color[v]] = s.label[v];
                const auto t3 = now();
                const auto b  = check(q, ql, f, 1);
                const auto t4 = now();
                for (std::size_t v = 0; v < s.graph.size(); ++v)
                    if (a[x].test(v) != b[x].test(p.color[v])) { std::puts("MISMATCH"); return 1; }
                refine_ms = std::min(refine_ms, ms(t0, t1) + ms(t2, t3));
                full      = std::min(full, ms(t1, t2));
                small     = std::min(small, ms(t3, t4));
            }
            std::printf("%d,%zu,%zu,%zu,%zu,%.4f,%.4f,%.5f\n", k, s.graph.size(), s.graph.target.size(), p.classes, p.history.size(), refine_ms, full, small);
            std::fflush(stdout);
        }
    }
}
