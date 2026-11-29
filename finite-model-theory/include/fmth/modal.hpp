// Modal logic on finite structures: formulas, a model checker, and the
// formulas that describe bisimilarity classes.
#ifndef FMTH_MODAL_HPP
#define FMTH_MODAL_HPP

#include <fmth/refine.hpp>

#include <string>

namespace fmth {

/** A set of states, one bit each. */
class States {
  public:
    explicit States(std::size_t n = 0) : d_size(n), d_word((n + 63) / 64, 0) {}
    auto test(std::size_t v) const -> bool { return (d_word[v / 64] >> (v % 64) & 1U) != 0; }
    void set(std::size_t v) { d_word[v / 64] |= std::uint64_t{1} << (v % 64); }
    auto words() -> std::vector<std::uint64_t>& { return d_word; }
    auto words() const -> const std::vector<std::uint64_t>& { return d_word; }
    void trim() {
        if (d_size % 64 != 0) d_word.back() &= (std::uint64_t{1} << (d_size % 64)) - 1;
    }
    friend auto operator==(const States&, const States&) -> bool = default;

  private:
    std::size_t                d_size;
    std::vector<std::uint64_t> d_word;
};

/** Formulas share subformulas, so they are stored as nodes of a table. Each
 * node refers only to earlier ones. */
struct Formulas {
    enum class Op { label, negate, both, diamond };
    struct Node {
        Op          op;
        std::size_t a, b; // label value, or operands
    };
    std::vector<Node> node;

    auto label(Color c) -> std::size_t { return add({Op::label, c, 0}); }
    auto negate(std::size_t f) -> std::size_t { return add({Op::negate, f, 0}); }
    auto both(std::size_t f, std::size_t g) -> std::size_t { return add({Op::both, f, g}); }
    auto diamond(std::size_t f) -> std::size_t { return add({Op::diamond, f, 0}); }

  private:
    auto add(Node n) -> std::size_t {
        node.push_back(n);
        return node.size() - 1;
    }
};

/** The states satisfying each formula of the table. One pass, bottom-up:
 * O(formulas * (states + edges)). */
inline auto check(const Graph& g, const std::vector<Color>& label, const Formulas& f,
                  int threads = omp_get_max_threads()) -> std::vector<States> {
    std::vector<States> truth;
    truth.reserve(f.node.size());
    const std::int64_t words = static_cast<std::int64_t>((g.size() + 63) / 64);
    for (const auto& node : f.node) {
        States out(g.size());
        auto&  w = out.words();
#pragma omp parallel for num_threads(threads) schedule(static)
        for (std::int64_t i = 0; i < words; ++i) {
            switch (node.op) {
            case Formulas::Op::negate: w[i] = ~truth[node.a].words()[i]; break;
            case Formulas::Op::both: w[i] = truth[node.a].words()[i] & truth[node.b].words()[i]; break;
            case Formulas::Op::label:
            case Formulas::Op::diamond: {
                const std::size_t end = std::min<std::size_t>(g.size(), static_cast<std::size_t>(i) * 64 + 64);
                for (std::size_t v = static_cast<std::size_t>(i) * 64; v < end; ++v) {
                    bool holds = false;
                    if (node.op == Formulas::Op::label) {
                        holds = label[v] == node.a;
                    } else {
                        for (Vertex u : g.row(v)) {
                            if (truth[node.a].test(u)) { holds = true; break; }
                        }
                    }
                    w[i] |= std::uint64_t{holds} << (v % 64);
                }
            }
            }
        }
        out.trim();
        truth.push_back(std::move(out));
    }
    return truth;
}

/** For each class of the partition reached after `depth` rounds, a modal
 * formula of that depth true exactly at its members:
 *
 *   chi_0(v)   = label(v)
 *   chi_k+1(v) = chi_0(v) & AND_{C seen} <>chi_k(C) & ~<>~(OR_{C seen} chi_k(C)).
 *
 * Returns the index of the formula for each colour of refine<Count::no>. */
inline auto characteristic(const Graph& g, const std::vector<Color>& label, std::size_t depth, Formulas& f)
    -> std::vector<std::size_t> {
    std::vector<std::size_t> previous;
    std::vector<Color>       before;
    for (std::size_t k = 0; k <= depth; ++k) {
        const Partition          p = refine<Count::no>(g, label, 1, k);
        std::vector<std::size_t> chi(p.classes, static_cast<std::size_t>(-1));
        std::vector<std::size_t> can; // <>chi for each class of the round before
        if (k != 0) for (std::size_t c : previous) can.push_back(f.diamond(c));
        for (std::size_t v = 0; v < g.size(); ++v) {
            std::size_t& out = chi[p.color[v]];
            if (out != static_cast<std::size_t>(-1)) continue;
            std::size_t formula = f.label(label[v]);
            if (k != 0) {
                std::vector<Color> seen;
                detail::view<Count::no>(g, before, v, seen);
                std::vector<char> is_seen(previous.size(), 0);
                for (Color c : seen) {
                    is_seen[c] = 1;
                    formula    = f.both(formula, can[c]);
                }
                // The classes partition the states, so "every successor lies in
                // a seen class" is "no successor lies in an unseen one".
                for (std::size_t c = 0; c < previous.size(); ++c) {
                    if (is_seen[c] == 0) formula = f.both(formula, f.negate(can[c]));
                }
            }
            out = formula;
        }
        previous = std::move(chi);
        before   = p.color;
    }
    return previous;
}

/** One state per class; an edge between classes when some member has one. */
inline auto quotient(const Graph& g, const Partition& p) -> Graph {
    std::vector<Vertex> member(p.classes);
    for (std::size_t v = 0; v < g.size(); ++v) member[p.color[v]] = static_cast<Vertex>(v);
    Graph              q;
    std::vector<Color> seen;
    for (Vertex v : member) {
        detail::view<Count::no>(g, p.color, v, seen);
        q.target.insert(q.target.end(), seen.begin(), seen.end());
        q.offset.push_back(q.target.size());
    }
    return q;
}

} // namespace fmth
#endif
