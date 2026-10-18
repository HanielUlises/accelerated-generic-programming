#pragma once
// Bilinear matrix multiplication schemes and their exact verification.
//
// A scheme <M, K, N : R> computes the M x K by K x N product with R products
//   P_r = (sum_{ij} U[r][ij] A_ij) * (sum_{jk} V[r][jk] B_jk),
//   C_ik = sum_r W[r][ik] P_r.
// It is correct over every commutative or non-commutative ring containing its
// coefficients iff the Brent equations hold:
//   sum_r U[r][i j] V[r][j' k] W[r][i' k'] = [j = j'] [i = i'] [k = k'].

#include <array>
#include <cstddef>
#include <cstdint>
#include <numeric>

#include "fmm/rational.hpp"
#include "fmm/schemes/dps48.hpp"

namespace fmm {

template <std::size_t M, std::size_t K, std::size_t N, std::size_t R>
struct BilinearScheme {
    static constexpr std::size_t m = M, k = K, n = N, rank = R;
    std::array<std::array<Rational, M * K>, R> U{};
    std::array<std::array<Rational, K * N>, R> V{};
    std::array<std::array<Rational, M * N>, R> W{};
};

namespace detail {

template <std::size_t R, std::size_t L>
constexpr std::int64_t common_denominator(const std::array<std::array<Rational, L>, R>& a) {
    std::int64_t d = 1;
    for (const auto& row : a)
        for (const auto& x : row) d = std::lcm(d, x.den);
    return d;
}

template <std::size_t R, std::size_t L>
constexpr std::array<std::array<std::int64_t, L>, R>
scaled(const std::array<std::array<Rational, L>, R>& a, std::int64_t d) {
    std::array<std::array<std::int64_t, L>, R> out{};
    for (std::size_t r = 0; r < R; ++r)
        for (std::size_t i = 0; i < L; ++i) out[r][i] = a[r][i].num * (d / a[r][i].den);
    return out;
}

}  // namespace detail

// Number of Brent equations that fail; zero iff the scheme is an exact
// decomposition of the matrix multiplication tensor <M, K, N>.  The check is in
// integer arithmetic after clearing denominators, so it is exact.
template <std::size_t M, std::size_t K, std::size_t N, std::size_t R>
constexpr std::size_t brent_violations(const BilinearScheme<M, K, N, R>& s) {
    const std::int64_t du = detail::common_denominator(s.U);
    const std::int64_t dv = detail::common_denominator(s.V);
    const std::int64_t dw = detail::common_denominator(s.W);
    const auto u = detail::scaled(s.U, du);
    const auto v = detail::scaled(s.V, dv);
    const auto w = detail::scaled(s.W, dw);
    const std::int64_t one = du * dv * dw;

    std::size_t violations = 0;
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t j = 0; j < K; ++j)
            for (std::size_t j2 = 0; j2 < K; ++j2)
                for (std::size_t k = 0; k < N; ++k)
                    for (std::size_t i2 = 0; i2 < M; ++i2)
                        for (std::size_t k2 = 0; k2 < N; ++k2) {
                            std::int64_t sum = 0;
                            for (std::size_t r = 0; r < R; ++r) {
                                const std::int64_t a = u[r][i * K + j];
                                const std::int64_t b = v[r][j2 * N + k];
                                if (a == 0 || b == 0) continue;
                                sum += a * b * w[r][i2 * N + k2];
                            }
                            const bool expected = j == j2 && i == i2 && k == k2;
                            if (sum != (expected ? one : 0)) ++violations;
                        }
    return violations;
}

// Additions needed to form the linear combinations naively, block by block,
// without sharing common subexpressions.
template <std::size_t M, std::size_t K, std::size_t N, std::size_t R>
constexpr std::size_t naive_addition_count(const BilinearScheme<M, K, N, R>& s) {
    auto count = [](const auto& rows) {
        std::size_t total = 0;
        for (const auto& row : rows) {
            std::size_t nz = 0;
            for (const auto& x : row) nz += !x.is_zero();
            total += nz > 0 ? nz - 1 : 0;
        }
        return total;
    };
    // W is read by columns: C_ik receives one term per nonzero W[r][ik].
    std::size_t out = 0;
    for (std::size_t c = 0; c < M * N; ++c) {
        std::size_t nz = 0;
        for (std::size_t r = 0; r < R; ++r) nz += !s.W[r][c].is_zero();
        out += nz > 0 ? nz - 1 : 0;
    }
    return count(s.U) + count(s.V) + out;
}

namespace schemes {

// The classical algorithm, as a reference decomposition of rank M K N.
template <std::size_t M, std::size_t K, std::size_t N>
constexpr BilinearScheme<M, K, N, M * K * N> classical() {
    BilinearScheme<M, K, N, M * K * N> s;
    std::size_t r = 0;
    for (std::size_t i = 0; i < M; ++i)
        for (std::size_t j = 0; j < K; ++j)
            for (std::size_t k = 0; k < N; ++k, ++r) {
                s.U[r][i * K + j] = 1;
                s.V[r][j * N + k] = 1;
                s.W[r][i * N + k] = 1;
            }
    return s;
}

// V. Strassen, Gaussian elimination is not optimal, Numer. Math. 13 (1969).
// Block order: 0 = (1,1), 1 = (1,2), 2 = (2,1), 3 = (2,2).
inline constexpr BilinearScheme<2, 2, 2, 7> strassen{
    .U = {{{1, 0, 0, 1}, {0, 0, 1, 1}, {1, 0, 0, 0}, {0, 0, 0, 1},
           {1, 1, 0, 0}, {-1, 0, 1, 0}, {0, 1, 0, -1}}},
    .V = {{{1, 0, 0, 1}, {1, 0, 0, 0}, {0, 1, 0, -1}, {-1, 0, 1, 0},
           {0, 0, 0, 1}, {1, 1, 0, 0}, {0, 0, 1, 1}}},
    .W = {{{1, 0, 0, 1}, {0, 0, 1, -1}, {0, 1, 0, 1}, {1, 0, 1, 0},
           {-1, 1, 0, 0}, {0, 0, 0, 1}, {1, 0, 0, 0}}},
};

// Winograd's variant of Strassen's algorithm, written out as a decomposition.
// The 15-addition schedule is in strassen_winograd() in matmul.hpp.
//   P1 = A11 B11              P2 = A12 B21
//   P3 = (A12 - A21 - A22 + A11) B22
//   P4 = A22 (B22 - B12 + B11 - B21)
//   P5 = (A21 + A22)(B12 - B11)
//   P6 = (A21 + A22 - A11)(B22 - B12 + B11)
//   P7 = (A11 - A21)(B22 - B12)
//   C11 = P1 + P2,  C12 = P1 + P6 + P5 + P3,
//   C21 = P1 + P6 + P7 - P4,  C22 = P1 + P6 + P7 + P5
inline constexpr BilinearScheme<2, 2, 2, 7> winograd{
    .U = {{{1, 0, 0, 0}, {0, 1, 0, 0}, {1, 1, -1, -1}, {0, 0, 0, 1},
           {0, 0, 1, 1}, {-1, 0, 1, 1}, {1, 0, -1, 0}}},
    .V = {{{1, 0, 0, 0}, {0, 0, 1, 0}, {0, 0, 0, 1}, {1, -1, -1, 1},
           {-1, 1, 0, 0}, {1, -1, 0, 1}, {0, -1, 0, 1}}},
    .W = {{{1, 1, 1, 1}, {1, 0, 0, 0}, {0, 1, 0, 0}, {0, 0, -1, 0},
           {0, 1, 0, 1}, {0, 1, 1, 1}, {0, 0, 1, 1}}},
};

// Rank-48 rational scheme for 4 x 4 (Dumas, Pernet, Sedoglavic 2025).
inline constexpr BilinearScheme<4, 4, 4, 48> dps48{
    .U = dps48_data::U, .V = dps48_data::V, .W = dps48_data::W};

}  // namespace schemes
}  // namespace fmm
