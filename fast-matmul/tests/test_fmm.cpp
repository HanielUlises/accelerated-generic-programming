// Correctness tests.  The exact checks run during translation; the rest
// compares every algorithm with the classical product on random inputs.

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <span>
#include <string_view>
#include <utility>

#include "counted.hpp"
#include "fmm/matmul.hpp"
#include "fmm/scheme.hpp"
#include "fmm/tripling.hpp"

using namespace fmm;

// ------------------------------------------------ exact, at compile time

static_assert(brent_violations(schemes::classical<2, 3, 4>()) == 0);
static_assert(brent_violations(schemes::strassen) == 0);
static_assert(brent_violations(schemes::winograd) == 0);
static_assert(brent_violations(schemes::dps48) == 0);

// The check is not vacuous: one changed coefficient breaks it.
static_assert([] {
    auto s = schemes::strassen;
    s.W[6][0] = 0;
    return brent_violations(s);
}() > 0);
static_assert([] {
    auto s = schemes::dps48;
    s.U[17][5] = s.U[17][5] + Rational{1, 8};
    return brent_violations(s);
}() > 0);

static_assert(tripling_violations(1, 1) == 0);
static_assert(tripling_violations(2, 1) == 0);
static_assert(tripling_violations(2, 4) == 0);
static_assert(tripling_violations(3, 2) == 0);
static_assert(tripling_violations(4, 3) == 0);

// ------------------------------------------------ run time

namespace {

int failures = 0;

void expect(bool ok, const char* what, std::size_t m, std::size_t k, std::size_t n) {
    if (!ok) {
        ++failures;
        std::printf("FAIL %s at %zux%zux%zu\n", what, m, k, n);
    }
}

template <class T>
Matrix<T> random_int_matrix(std::size_t r, std::size_t c, std::mt19937_64& g, int range) {
    std::uniform_int_distribution<int> d(-range, range);
    Matrix<T> m(r, c);
    for (auto& x : m.data) x = T(d(g));
    return m;
}

template <class T>
bool equal(const Matrix<T>& a, const Matrix<T>& b) {
    return a.data == b.data;
}

void products_agree(std::mt19937_64& g) {
    const std::size_t shapes[][3] = {
        {1, 1, 1},  {2, 2, 2},    {3, 3, 3},     {4, 4, 4},    {5, 7, 3},    {16, 16, 16},
        {17, 17, 17}, {31, 33, 29}, {64, 64, 64}, {100, 100, 100}, {127, 129, 128},
        {37, 64, 23}, {200, 150, 90}, {256, 256, 256}};
    for (const auto& [m, k, n] : shapes) {
        // Small integers: every intermediate value, including the eighths of
        // the rank-48 scheme, is exactly representable, so equality is exact.
        auto A = random_int_matrix<double>(m, k, g, 8);
        auto B = random_int_matrix<double>(k, n, g, 8);
        Matrix<double> ref(m, n), C(m, n);
        naive(view(std::as_const(A)), view(std::as_const(B)), view(ref));

        auto a = view(std::as_const(A));
        auto b = view(std::as_const(B));
        blocked(a, b, view(C));
        expect(equal(C, ref), "blocked", m, k, n);
        for (std::size_t cutoff : {1, 3, 8}) {
            recursive(schemes::strassen, a, b, view(C), cutoff);
            expect(equal(C, ref), "strassen", m, k, n);
            recursive(schemes::winograd, a, b, view(C), cutoff);
            expect(equal(C, ref), "winograd (generic)", m, k, n);
            strassen_winograd(a, b, view(C), cutoff);
            expect(equal(C, ref), "winograd (scheduled)", m, k, n);
            recursive(schemes::dps48, a, b, view(C), cutoff);
            expect(equal(C, ref), "dps48", m, k, n);
        }
    }
}

// The same in exact rational arithmetic, with deep recursion.
void products_agree_rational(std::mt19937_64& g) {
    for (std::size_t n : {4, 16, 18, 64}) {
        auto A = random_int_matrix<Rational>(n, n, g, 100);
        auto B = random_int_matrix<Rational>(n, n, g, 100);
        Matrix<Rational> ref(n, n), C(n, n);
        naive(view(std::as_const(A)), view(std::as_const(B)), view(ref));
        recursive(schemes::dps48, view(std::as_const(A)), view(std::as_const(B)), view(C), 1);
        expect(equal(C, ref), "dps48 over Q", n, n, n);
        strassen_winograd(view(std::as_const(A)), view(std::as_const(B)), view(C), 1);
        expect(equal(C, ref), "winograd over Q", n, n, n);
    }
}

// Counts are measured by running on counted scalars.  For n = 2^L c with
// cutoff c, the recursion must perform 7^L c^3 (Strassen) or 48^(L/2) c^3
// (rank 48) scalar multiplications; the check confirms the recursion depth.
void counts() {
    using test::Counted, test::ops;
    std::mt19937_64 g(7);
    auto run = [&](std::string_view name, std::size_t n, std::size_t cutoff, auto f) {
        auto A = random_int_matrix<Counted>(n, n, g, 4);
        auto B = random_int_matrix<Counted>(n, n, g, 4);
        Matrix<Counted> C(n, n);
        ops = {};
        f(view(std::as_const(A)), view(std::as_const(B)), view(C), cutoff);
        std::printf("  %-22s n=%4zu cutoff=%3zu  mul=%11zu  add=%11zu  scale=%9zu\n",
                    name.data(), n, cutoff, ops.mul, ops.add, ops.scale);
        return ops;
    };
    std::printf("operation counts:\n");
    for (std::size_t n : {64, 256}) {
        const auto c = run("classical", n, 0, [](auto a, auto b, auto c, std::size_t) { blocked(a, b, c); });
        expect(c.mul == n * n * n && c.add == n * n * (n - 1), "classical count", n, n, n);
        const auto s = run("strassen", n, 16, [](auto a, auto b, auto c, std::size_t k) {
            recursive(schemes::strassen, a, b, c, k);
        });
        std::size_t L = 0;
        for (std::size_t m = n; m > 16; m /= 2) ++L;
        expect(s.mul == static_cast<std::size_t>(std::pow(7.0, double(L))) * 16 * 16 * 16, "strassen count", n, n, n);
        run("winograd (generic)", n, 16, [](auto a, auto b, auto c, std::size_t k) {
            recursive(schemes::winograd, a, b, c, k);
        });
        run("winograd (scheduled)", n, 16, [](auto a, auto b, auto c, std::size_t k) {
            strassen_winograd(a, b, c, k);
        });
        const auto d = run("dps48", n, 16, [](auto a, auto b, auto c, std::size_t k) {
            recursive(schemes::dps48, a, b, c, k);
        });
        expect(d.mul == static_cast<std::size_t>(std::pow(48.0, double(L) / 2)) * 16 * 16 * 16, "dps48 count", n, n, n);
    }
    std::printf("additions per level, naive evaluation: strassen %zu, winograd %zu, dps48 %zu\n",
                naive_addition_count(schemes::strassen), naive_addition_count(schemes::winograd),
                naive_addition_count(schemes::dps48));
}

void tripling(std::mt19937_64& g) {
    auto direct = [](auto x, auto y) { return schoolbook(x, y); };
    for (std::size_t a : {1, 2, 3, 5, 8})
        for (std::size_t h : {1, 2, 4, 7}) {
            std::uniform_int_distribution<int> d(-50, 50);
            auto fill = [&](std::size_t len) {
                std::vector<double> v(len);
                for (auto& x : v) x = d(g);
                return v;
            };
            const auto A = fill(a), P1 = fill(h), P2 = fill(h), Q = fill(h + a - 1);
            const auto r = shifted_tripling_exact<double>(A, P1, P2, Q, 0.5, direct);
            const auto f1 = schoolbook<double>(A, P1), f2 = schoolbook<double>(A, P2);
            const auto aq = schoolbook<double>(A, Q);
            expect(r.full1 == f1 && r.full2 == f2, "tripling full products", a, h, 0);
            bool mid_ok = r.mid.size() == h;
            for (std::size_t t = 0; t < h && mid_ok; ++t) mid_ok = r.mid[t] == aq[a - 1 + t];
            expect(mid_ok, "tripling middle product", a, h, 0);

            // With a numeric eps the full products are off by eps times
            // coefficients of A Q; the error must shrink in proportion to eps.
            double e1 = 0, e2 = 0;
            for (double eps : {1e-3, 1e-6}) {
                auto approx = shifted_tripling<double>(A, P1, P2, Q, eps, 1 / eps, direct);
                double err = 0;
                for (std::size_t t = 0; t < f1.size(); ++t) err = std::max(err, std::abs(approx.full1[t] - f1[t]));
                (eps == 1e-3 ? e1 : e2) = err;
            }
            if (a > 1) expect(e2 < e1 * 1e-2, "tripling error ~ eps", a, h, 0);
        }

    // Rational interpolation realises the bilinear rank: the source product
    // costs a + (3h + a - 1) - 1 multiplications.
    std::size_t nonscalar = 0;
    auto counted = [&](std::span<const Rational> x, std::span<const Rational> y) { return interpolated(x, y, nonscalar); };
    const std::size_t a = 4, h = 3;
    std::vector<Rational> A{3, -1, 4, 1}, P1{5, 9, -2}, P2{6, 5, 3}, Q{5, -8, 9, 7, 9, 3};
    auto r = shifted_tripling<Rational>(A, P1, P2, Q, Rational{1}, Rational{1}, counted);
    expect(nonscalar == a + (3 * h + a - 1) - 1, "interpolation count", a, h, 0);
    const auto aq = schoolbook<Rational>(A, Q);
    const std::vector<Rational> mid(aq.begin() + a - 1, aq.begin() + a - 1 + h);
    expect(r.mid == mid,
           "middle product over Q", a, h, 0);
    std::printf("shifted tripling a=%zu h=%zu: one source product of rank %zu\n", a, h, nonscalar);
}

}  // namespace

int main() {
    std::mt19937_64 g(20261221);
    products_agree(g);
    products_agree_rational(g);
    tripling(g);
    counts();
    if (failures) {
        std::printf("%d failure(s)\n", failures);
        return EXIT_FAILURE;
    }
    std::printf("all tests passed\n");
}
