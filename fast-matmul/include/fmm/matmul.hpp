#pragma once
// Dense matrix products: classical kernels and recursive application of a
// bilinear scheme.  Every function computes C = A B and overwrites C.

#include <algorithm>
#include <cassert>
#include <concepts>
#include <cstddef>
#include <utility>
#include <vector>

#include "fmm/rational.hpp"
#include "fmm/scheme.hpp"

namespace fmm {

template <class T>
struct Matrix {
    std::size_t rows = 0, cols = 0;
    std::vector<T> data;

    Matrix() = default;
    Matrix(std::size_t r, std::size_t c) : rows(r), cols(c), data(r * c, T{}) {}

    T&       operator()(std::size_t i, std::size_t j)       { return data[i * cols + j]; }
    const T& operator()(std::size_t i, std::size_t j) const { return data[i * cols + j]; }
};

// A strided window into a row-major matrix.
template <class T>
struct View {
    T*          ptr;
    std::size_t rows, cols, ld;

    T& operator()(std::size_t i, std::size_t j) const { return ptr[i * ld + j]; }
    View block(std::size_t i0, std::size_t j0, std::size_t r, std::size_t c) const {
        return {ptr + i0 * ld + j0, r, c, ld};
    }
};

template <class T> View<T>       view(Matrix<T>& m)       { return {m.data.data(), m.rows, m.cols, m.cols}; }
template <class T> View<const T> view(const Matrix<T>& m) { return {m.data.data(), m.rows, m.cols, m.cols}; }
template <class T> View<const T> readonly(View<T> v)      { return {v.ptr, v.rows, v.cols, v.ld}; }

// How a rational coefficient acts on a scalar.  Counted scalars (tests) supply
// their own so that scaling by a constant is counted apart from multiplication.
template <class T>
struct coefficient {
    static T make(const Rational& q) {
        if constexpr (std::same_as<T, Rational>) return q;
        else return static_cast<T>(q.to_double());
    }
};

// ---------------------------------------------------------------- classical

// i-k-j order: the innermost loop runs along rows of B and C.
template <class T>
void naive(View<const T> A, View<const T> B, View<T> C) {
    assert(A.cols == B.rows && C.rows == A.rows && C.cols == B.cols);
    for (std::size_t i = 0; i < A.rows; ++i) {
        T* c = &C(i, 0);
        if (A.cols == 0) { std::fill(c, c + C.cols, T{}); continue; }
        const T a0 = A(i, 0);
        const T* b0 = &B(0, 0);
        for (std::size_t j = 0; j < C.cols; ++j) c[j] = a0 * b0[j];
        for (std::size_t k = 1; k < A.cols; ++k) {
            const T a = A(i, k);
            const T* b = &B(k, 0);
            for (std::size_t j = 0; j < C.cols; ++j) c[j] += a * b[j];
        }
    }
}

// Cache blocking around the same i-k-j loop.  Tile sizes were chosen for a
// 32 KiB L1 / 256 KiB-2 MiB L2 part and are not tuned further.
template <class T>
void blocked(View<const T> A, View<const T> B, View<T> C) {
    constexpr std::size_t MB = 64, KB = 128, NB = 256;
    assert(A.cols == B.rows && C.rows == A.rows && C.cols == B.cols);
    if (A.cols == 0) {
        for (std::size_t i = 0; i < C.rows; ++i) std::fill(&C(i, 0), &C(i, 0) + C.cols, T{});
        return;
    }
    for (std::size_t k0 = 0; k0 < A.cols; k0 += KB) {
        const std::size_t k1 = std::min(A.cols, k0 + KB);
        for (std::size_t i0 = 0; i0 < A.rows; i0 += MB) {
            const std::size_t i1 = std::min(A.rows, i0 + MB);
            for (std::size_t j0 = 0; j0 < C.cols; j0 += NB) {
                const std::size_t j1 = std::min(C.cols, j0 + NB);
                for (std::size_t i = i0; i < i1; ++i) {
                    T* c = &C(i, 0);
                    std::size_t k = k0;
                    if (k0 == 0) {  // the first panel assigns, so no addition to zero is performed
                        const T a = A(i, 0);
                        const T* b = &B(0, 0);
                        for (std::size_t j = j0; j < j1; ++j) c[j] = a * b[j];
                        k = 1;
                    }
                    for (; k < k1; ++k) {
                        const T a = A(i, k);
                        const T* b = &B(k, 0);
                        for (std::size_t j = j0; j < j1; ++j) c[j] += a * b[j];
                    }
                }
            }
        }
    }
}

// The kernel used below the recursion cutoff, unless another is supplied.
struct BlockedKernel {
    template <class T>
    void operator()(View<const T> A, View<const T> B, View<T> C) const { blocked(A, B, C); }
};

// ---------------------------------------------------------------- helpers

namespace detail {

template <class T>
void copy(View<const T> src, View<T> dst) {
    for (std::size_t i = 0; i < src.rows; ++i)
        std::copy(&src(i, 0), &src(i, 0) + src.cols, &dst(i, 0));
}

// dst = c * src, with c = +1 and -1 treated as copy and negation.
template <class T>
void assign_scaled(View<T> dst, View<const T> src, const Rational& c) {
    for (std::size_t i = 0; i < dst.rows; ++i) {
        T* d = &dst(i, 0);
        const T* s = &src(i, 0);
        if (c == Rational{1}) for (std::size_t j = 0; j < dst.cols; ++j) d[j] = s[j];
        else if (c == Rational{-1}) for (std::size_t j = 0; j < dst.cols; ++j) d[j] = -s[j];
        else {
            const auto q = coefficient<T>::make(c);
            for (std::size_t j = 0; j < dst.cols; ++j) d[j] = q * s[j];
        }
    }
}

// dst += c * src.
template <class T>
void add_scaled(View<T> dst, View<const T> src, const Rational& c) {
    for (std::size_t i = 0; i < dst.rows; ++i) {
        T* d = &dst(i, 0);
        const T* s = &src(i, 0);
        if (c == Rational{1}) for (std::size_t j = 0; j < dst.cols; ++j) d[j] += s[j];
        else if (c == Rational{-1}) for (std::size_t j = 0; j < dst.cols; ++j) d[j] -= s[j];
        else {
            const auto q = coefficient<T>::make(c);
            for (std::size_t j = 0; j < dst.cols; ++j) d[j] += q * s[j];
        }
    }
}

// dst = src - dst.
template <class T>
void subtract_from(View<T> dst, View<const T> src) {
    for (std::size_t i = 0; i < dst.rows; ++i) {
        T* d = &dst(i, 0);
        const T* s = &src(i, 0);
        for (std::size_t j = 0; j < dst.cols; ++j) d[j] = s[j] - d[j];
    }
}

inline std::size_t round_up(std::size_t x, std::size_t m) { return (x + m - 1) / m * m; }

// Runs f on zero-padded copies whose dimensions are multiples of (bm, bk, bn).
template <class T, class F>
void with_padding(View<const T> A, View<const T> B, View<T> C,
                  std::size_t bm, std::size_t bk, std::size_t bn, F&& f) {
    const std::size_t m = round_up(A.rows, bm), k = round_up(A.cols, bk), n = round_up(B.cols, bn);
    Matrix<T> Ap(m, k), Bp(k, n), Cp(m, n);
    copy(A, view(Ap).block(0, 0, A.rows, A.cols));
    copy(B, view(Bp).block(0, 0, B.rows, B.cols));
    f(view(std::as_const(Ap)), view(std::as_const(Bp)), view(Cp));
    copy(readonly(view(Cp).block(0, 0, C.rows, C.cols)), C);
}

}  // namespace detail

// ---------------------------------------------------------------- recursion

// Applies `scheme` recursively until a dimension falls to `cutoff` or below,
// then calls the blocked kernel.  Dimensions that are not multiples of the
// scheme's block shape are zero-padded at that level.
template <class T, std::size_t M, std::size_t K, std::size_t N, std::size_t R, class Base = BlockedKernel>
void recursive(const BilinearScheme<M, K, N, R>& s, View<const T> A, View<const T> B, View<T> C,
               std::size_t cutoff, const Base& base = {}) {
    assert(A.cols == B.rows && C.rows == A.rows && C.cols == B.cols);
    if (A.rows <= cutoff || A.cols <= cutoff || B.cols <= cutoff) return base(A, B, C);
    if (A.rows % M || A.cols % K || B.cols % N) {
        return detail::with_padding(A, B, C, M, K, N, [&](auto a, auto b, auto c) {
            recursive(s, a, b, c, cutoff, base);
        });
    }
    const std::size_t m = A.rows / M, k = A.cols / K, n = B.cols / N;
    Matrix<T> S(m, k), Tm(k, n), P(m, n);
    std::array<bool, M * N> written{};

    for (std::size_t r = 0; r < R; ++r) {
        bool first = true;
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t j = 0; j < K; ++j) {
                const Rational& c = s.U[r][i * K + j];
                if (c.is_zero()) continue;
                auto blk = A.block(i * m, j * k, m, k);
                first ? detail::assign_scaled(view(S), blk, c) : detail::add_scaled(view(S), blk, c);
                first = false;
            }
        first = true;
        for (std::size_t j = 0; j < K; ++j)
            for (std::size_t q = 0; q < N; ++q) {
                const Rational& c = s.V[r][j * N + q];
                if (c.is_zero()) continue;
                auto blk = B.block(j * k, q * n, k, n);
                first ? detail::assign_scaled(view(Tm), blk, c) : detail::add_scaled(view(Tm), blk, c);
                first = false;
            }
        recursive(s, view(std::as_const(S)), view(std::as_const(Tm)), view(P), cutoff, base);
        for (std::size_t i = 0; i < M; ++i)
            for (std::size_t q = 0; q < N; ++q) {
                const Rational& c = s.W[r][i * N + q];
                if (c.is_zero()) continue;
                auto blk = C.block(i * m, q * n, m, n);
                auto p = view(std::as_const(P));
                written[i * N + q] ? detail::add_scaled(blk, p, c) : detail::assign_scaled(blk, p, c);
                written[i * N + q] = true;
            }
    }
}

// Strassen-Winograd with the 7-multiplication, 15-addition schedule
// (S. Winograd 1971; schedule as in Boyer, Dumas, Pernet, Zhou, ISSAC 2009).
template <class T, class Base = BlockedKernel>
void strassen_winograd(View<const T> A, View<const T> B, View<T> C, std::size_t cutoff,
                       const Base& base = {}) {
    assert(A.cols == B.rows && C.rows == A.rows && C.cols == B.cols);
    if (A.rows <= cutoff || A.cols <= cutoff || B.cols <= cutoff) return base(A, B, C);
    if (A.rows % 2 || A.cols % 2 || B.cols % 2) {
        return detail::with_padding(A, B, C, 2, 2, 2, [&](auto a, auto b, auto c) {
            strassen_winograd(a, b, c, cutoff, base);
        });
    }
    const std::size_t m = A.rows / 2, k = A.cols / 2, n = B.cols / 2;
    auto A11 = A.block(0, 0, m, k), A12 = A.block(0, k, m, k);
    auto A21 = A.block(m, 0, m, k), A22 = A.block(m, k, m, k);
    auto B11 = B.block(0, 0, k, n), B12 = B.block(0, n, k, n);
    auto B21 = B.block(k, 0, k, n), B22 = B.block(k, n, k, n);
    auto C11 = C.block(0, 0, m, n), C12 = C.block(0, n, m, n);
    auto C21 = C.block(m, 0, m, n), C22 = C.block(m, n, m, n);

    Matrix<T> Sm(m, k), Tm(k, n), Pm(m, n);
    auto S = view(Sm), Tv = view(Tm), P = view(Pm);
    auto cS = readonly(S), cT = readonly(Tv), cP = readonly(P);
    using detail::add_scaled, detail::assign_scaled;
    const Rational one{1}, neg{-1};

    // One block addition per commented line; 15 in total.
    assign_scaled(S, A11, one);  add_scaled(S, A21, neg);   // S3 = A11 - A21
    assign_scaled(Tv, B22, one); add_scaled(Tv, B12, neg);  // T3 = B22 - B12
    strassen_winograd(cS, cT, C21, cutoff, base);               // P7 = S3 T3   -> C21
    assign_scaled(S, A21, one);  add_scaled(S, A22, one);   // S1 = A21 + A22
    assign_scaled(Tv, B12, one); add_scaled(Tv, B11, neg);  // T1 = B12 - B11
    strassen_winograd(cS, cT, C22, cutoff, base);               // P5 = S1 T1   -> C22
    add_scaled(S, A11, neg);                                 // S2 = S1 - A11
    detail::subtract_from(Tv, B22);                          // T2 = B22 - T1
    strassen_winograd(cS, cT, C12, cutoff, base);               // P6 = S2 T2   -> C12
    detail::subtract_from(S, A12);                           // S4 = A12 - S2
    strassen_winograd(cS, B22, C11, cutoff, base);              // P3 = S4 B22  -> C11
    strassen_winograd(A11, B11, P, cutoff, base);               // P1
    add_scaled(C12, cP, one);                                // U2 = P1 + P6 -> C12
    add_scaled(C21, readonly(C12), one);                     // U3 = U2 + P7 -> C21
    add_scaled(C12, readonly(C22), one);                     // U4 = U2 + P5 -> C12
    add_scaled(C22, readonly(C21), one);                     // U7 = U3 + P5 -> C22
    add_scaled(C12, readonly(C11), one);                     // U5 = U4 + P3 -> C12
    add_scaled(Tv, B21, neg);                                // T4 = T2 - B21
    strassen_winograd(A22, cT, C11, cutoff, base);              // P4 = A22 T4  -> C11
    add_scaled(C21, readonly(C11), neg);                     // U6 = U3 - P4 -> C21
    strassen_winograd(A12, B21, C11, cutoff, base);             // P2
    add_scaled(C11, cP, one);                                // U1 = P1 + P2 -> C11
}

}  // namespace fmm
