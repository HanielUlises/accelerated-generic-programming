// Timing and accuracy of the products in fmm/matmul.hpp.
//
// usage: bench_fmm [--reps R] [--cutoff C] [--error] [--only a,b,...] [--base cblas] n1 n2 ...
// Each size is timed R times after one warm-up run; the minimum is reported.
// With --error, the max-norm error against a long double classical product is
// also reported (inputs uniform in [-1, 1]).  With --base cblas, the recursive
// algorithms call the system dgemm below the cutoff instead of the blocked loop.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <limits>
#include <random>
#include <string>
#include <utility>
#include <vector>

#include "fmm/matmul.hpp"

#ifdef FMM_HAVE_CBLAS
extern "C" {
#include <cblas.h>
}
#endif

using namespace fmm;
using Clock = std::chrono::steady_clock;

namespace {

Matrix<double> random_matrix(std::size_t n, std::mt19937_64& g) {
    std::uniform_real_distribution<double> d(-1.0, 1.0);
    Matrix<double> m(n, n);
    for (auto& x : m.data) x = d(g);
    return m;
}

Matrix<long double> reference(const Matrix<double>& A, const Matrix<double>& B) {
    const std::size_t n = A.rows;
    Matrix<long double> C(n, n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t k = 0; k < n; ++k) {
            const long double a = A(i, k);
            for (std::size_t j = 0; j < n; ++j) C(i, j) += a * static_cast<long double>(B(k, j));
        }
    return C;
}

double max_error(const Matrix<double>& C, const Matrix<long double>& ref) {
    long double e = 0;
    for (std::size_t i = 0; i < C.data.size(); ++i) e = std::max(e, std::fabs(C.data[i] - ref.data[i]));
    return static_cast<double>(e);
}

#ifdef FMM_HAVE_CBLAS
struct CblasKernel {
    void operator()(View<const double> a, View<const double> b, View<double> c) const {
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, int(a.rows), int(b.cols), int(a.cols), 1.0,
                    a.ptr, int(a.ld), b.ptr, int(b.ld), 0.0, c.ptr, int(c.ld));
    }
};
#endif

// classical<2,2,2> and classical<4,4,4> run through the same recursion as the
// fast schemes, with 8 and 64 products: they separate the effect of fewer
// multiplications from the effect of copying into contiguous blocks.
inline constexpr auto classical2 = schemes::classical<2, 2, 2>();
inline constexpr auto classical4 = schemes::classical<4, 4, 4>();

template <class Base>
void add_recursive(auto& algos, const std::string& suffix, std::size_t& cutoff) {
    algos.push_back({"rec8" + suffix, [&](auto a, auto b, auto c) { recursive(classical2, a, b, c, cutoff, Base{}); }});
    algos.push_back({"rec64" + suffix, [&](auto a, auto b, auto c) { recursive(classical4, a, b, c, cutoff, Base{}); }});
    algos.push_back({"strassen" + suffix, [&](auto a, auto b, auto c) { recursive(schemes::strassen, a, b, c, cutoff, Base{}); }});
    algos.push_back({"winograd" + suffix, [&](auto a, auto b, auto c) { strassen_winograd(a, b, c, cutoff, Base{}); }});
    algos.push_back({"dps48" + suffix, [&](auto a, auto b, auto c) { recursive(schemes::dps48, a, b, c, cutoff, Base{}); }});
}

}  // namespace

int main(int argc, char** argv) {
    int reps = 5;
    std::size_t cutoff = 128;
    bool error = false;
    std::string only;
    bool base_blas = false;
    std::vector<std::size_t> sizes;
    for (int i = 1; i < argc; ++i) {
        if (!std::strcmp(argv[i], "--reps") && i + 1 < argc) reps = std::atoi(argv[++i]);
        else if (!std::strcmp(argv[i], "--cutoff") && i + 1 < argc) cutoff = std::strtoul(argv[++i], nullptr, 10);
        else if (!std::strcmp(argv[i], "--only") && i + 1 < argc) only = std::string(",") + argv[++i] + ",";
        else if (!std::strcmp(argv[i], "--error")) error = true;
        else if (!std::strcmp(argv[i], "--base") && i + 1 < argc) base_blas = !std::strcmp(argv[++i], "cblas");
        else sizes.push_back(std::strtoul(argv[i], nullptr, 10));
    }
    if (sizes.empty()) sizes = {256, 512, 1024};

    using Fn = std::function<void(View<const double>, View<const double>, View<double>)>;
    std::vector<std::pair<std::string, Fn>> algos = {
        {"naive", [](auto a, auto b, auto c) { naive(a, b, c); }},
        {"blocked", [](auto a, auto b, auto c) { blocked(a, b, c); }},
    };
    add_recursive<BlockedKernel>(algos, "", cutoff);
#ifdef FMM_HAVE_CBLAS
    algos.push_back({"cblas", [](auto a, auto b, auto c) { CblasKernel{}(a, b, c); }});
    if (base_blas) add_recursive<CblasKernel>(algos, "+blas", cutoff);
    std::printf("# cblas = %s\n", FMM_BLAS_NAME);
#else
    if (base_blas) std::printf("# --base cblas ignored: built without CBLAS\n");
#endif
    std::printf("# reps=%d (minimum reported), cutoff=%zu, steady_clock\n", reps, cutoff);
    std::printf("%-14s %6s %12s %10s %12s\n", "algorithm", "n", "seconds", "GFLOP/s*", error ? "max_error" : "");

    std::mt19937_64 g(12345);
    for (std::size_t n : sizes) {
        const auto A = random_matrix(n, g), B = random_matrix(n, g);
        Matrix<long double> ref;
        if (error) ref = reference(A, B);
        for (auto& [name, f] : algos) {
            if (!only.empty() && only.find("," + name + ",") == std::string::npos) continue;
            Matrix<double> C(n, n);
            f(view(A), view(B), view(C));  // warm-up
            double best = std::numeric_limits<double>::infinity();
            for (int r = 0; r < reps; ++r) {
                const auto t0 = Clock::now();
                f(view(A), view(B), view(C));
                best = std::min(best, std::chrono::duration<double>(Clock::now() - t0).count());
            }
            const double gflops = 2.0 * double(n) * double(n) * double(n) / best * 1e-9;
            if (error) std::printf("%-14s %6zu %12.6f %10.2f %12.3e\n", name.c_str(), n, best, gflops, max_error(C, ref));
            else std::printf("%-14s %6zu %12.6f %10.2f\n", name.c_str(), n, best, gflops);
            std::fflush(stdout);
        }
    }
    std::printf("# * 2n^3 / time for every algorithm, i.e. classical-equivalent rate\n");
}
