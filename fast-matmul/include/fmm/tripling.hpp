#pragma once
// The shifted tripling of polynomial multiplication, written as a computation.
//
// Source: OpenAI, "An Upper Bound of 9/4 for the Matrix Multiplication
// Exponent", 2 October 2026, Lemma 4.2, where it is stated as a degeneration of
// the polynomial multiplication tensor C(a, 3h + a - 1) onto three copies of
// C(a, h).  R. Pass, arXiv:2610.28627, gives the same mechanism as an explicit
// packing with a formal parameter eps.  The version below follows that reading.
//
// Inputs: A of length a; P1, P2 of length h; Q of length h + a - 1.
//   Y = P1 + eps z^h Q + z^(2h+a-1) P2          (length 3h + a - 1)
//   Z = A Y                                     (one polynomial product)
//   Z[0 .. h+a-2]            = A P1 + O(eps)
//   Z[h+a-1 .. 2h+a-2] / eps = [z^(a-1) .. z^(a+h-2)] (A Q)   exactly
//   Z[2h+a-1 .. 3h+2a-3]     = A P2 + O(eps)
// The middle block of Z receives nothing from P1 or P2, so the middle product
// of A and Q is read off after division by eps.  The two outer blocks carry
// eps times the remaining coefficients of A Q.

#include <array>
#include <cstddef>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <vector>

#include "fmm/rational.hpp"

namespace fmm {

// Laurent polynomial in eps with exponents in [-Lo, Hi], integer coefficients.
struct EpsPoly {
    static constexpr int Lo = 2, Hi = 2;
    std::array<std::int64_t, Lo + Hi + 1> c{};

    constexpr EpsPoly() = default;
    constexpr EpsPoly(std::int64_t x) { c[Lo] = x; }
    static constexpr EpsPoly eps_pow(int e) {
        EpsPoly p;
        p.c[static_cast<std::size_t>(e + Lo)] = 1;
        return p;
    }
    constexpr std::int64_t operator[](int e) const { return c[static_cast<std::size_t>(e + Lo)]; }

    friend constexpr EpsPoly operator+(EpsPoly a, const EpsPoly& b) {
        for (std::size_t i = 0; i < a.c.size(); ++i) a.c[i] += b.c[i];
        return a;
    }
    friend constexpr EpsPoly operator-(EpsPoly a, const EpsPoly& b) {
        for (std::size_t i = 0; i < a.c.size(); ++i) a.c[i] -= b.c[i];
        return a;
    }
    friend constexpr EpsPoly operator*(const EpsPoly& a, const EpsPoly& b) {
        EpsPoly r;
        for (int i = -Lo; i <= Hi; ++i)
            for (int j = -Lo; j <= Hi; ++j) {
                const std::int64_t t = a[i] * b[j];
                if (t == 0) continue;
                if (i + j < -Lo || i + j > Hi) throw std::out_of_range("eps degree outside window");
                r.c[static_cast<std::size_t>(i + j + Lo)] += t;
            }
        return r;
    }
    constexpr EpsPoly& operator+=(const EpsPoly& b) { return *this = *this + b; }
    friend constexpr bool operator==(const EpsPoly&, const EpsPoly&) = default;
};

template <class T>
constexpr std::vector<T> schoolbook(std::span<const T> a, std::span<const T> b) {
    std::vector<T> z(a.size() + b.size() - 1, T{});
    for (std::size_t i = 0; i < a.size(); ++i)
        for (std::size_t j = 0; j < b.size(); ++j) z[i + j] += a[i] * b[j];
    return z;
}

// Polynomial product by evaluation at 0, 1, ..., s-1 and interpolation, over
// the rationals.  It performs exactly s = len(a) + len(b) - 1 multiplications
// of two input-dependent values, the bilinear rank of the product; every other
// operation is linear.  `nonscalar` is incremented once per such product.
inline std::vector<Rational> interpolated(std::span<const Rational> a, std::span<const Rational> b,
                                          std::size_t& nonscalar) {
    const std::size_t s = a.size() + b.size() - 1;
    auto eval = [](std::span<const Rational> p, std::int64_t x) {
        Rational v;
        for (std::size_t i = p.size(); i-- > 0;) v = v * Rational{x} + p[i];
        return v;
    };
    std::vector<Rational> y(s);
    for (std::size_t i = 0; i < s; ++i) {
        y[i] = eval(a, static_cast<std::int64_t>(i)) * eval(b, static_cast<std::int64_t>(i));
        ++nonscalar;
    }
    // Newton divided differences, then expansion into the monomial basis.
    for (std::size_t k = 1; k < s; ++k)
        for (std::size_t i = s - 1; i >= k; --i)
            y[i] = (y[i] - y[i - 1]) / Rational{static_cast<std::int64_t>(k)};
    std::vector<Rational> z(s);
    for (std::size_t k = s; k-- > 0;) {
        // z <- z * (x - k) + y[k]
        for (std::size_t i = s - 1; i > 0; --i) z[i] = z[i - 1] - Rational{static_cast<std::int64_t>(k)} * z[i];
        z[0] = Rational{-static_cast<std::int64_t>(k)} * z[0] + y[k];
    }
    return z;
}

template <class T>
struct TriplingResult {
    std::vector<T> full1;  // A P1,                 length a + h - 1
    std::vector<T> mid;    // middle product of A, Q, length h
    std::vector<T> full2;  // A P2,                 length a + h - 1
};

// One polynomial product of lengths (a, 3h + a - 1).  The full outputs are
// correct modulo eps; with a numeric eps they carry an error proportional to eps.
template <class T, class Mul>
constexpr TriplingResult<T> shifted_tripling(std::span<const T> A, std::span<const T> P1,
                                             std::span<const T> P2, std::span<const T> Q,
                                             const T& eps, const T& inv_eps, Mul&& mul) {
    const std::size_t a = A.size(), h = P1.size();
    if (P2.size() != h || Q.size() != h + a - 1) throw std::invalid_argument("shifted_tripling: lengths");
    std::vector<T> Y(3 * h + a - 1, T{});
    for (std::size_t j = 0; j < h; ++j) Y[j] = P1[j];
    for (std::size_t j = 0; j < h + a - 1; ++j) Y[h + j] += eps * Q[j];
    for (std::size_t j = 0; j < h; ++j) Y[2 * h + a - 1 + j] = P2[j];

    const std::vector<T> Z = mul(A, std::span<const T>(Y));

    TriplingResult<T> r;
    r.full1.assign(Z.begin(), Z.begin() + static_cast<std::ptrdiff_t>(h + a - 1));
    for (std::size_t t = 0; t < h; ++t) r.mid.push_back(inv_eps * Z[h + a - 1 + t]);
    r.full2.assign(Z.begin() + static_cast<std::ptrdiff_t>(2 * h + a - 1), Z.end());
    return r;
}

// Bini's interpolation in its smallest form.  The outputs are affine in eps,
// E + eps R, so the runs at eps = 1 and eps = -1 average to E.  Two products
// of lengths (a, 3h + a - 1); exact for any ring in which 2 is invertible.
template <class T, class Mul>
constexpr TriplingResult<T> shifted_tripling_exact(std::span<const T> A, std::span<const T> P1,
                                                   std::span<const T> P2, std::span<const T> Q,
                                                   const T& half, Mul&& mul) {
    auto plus = shifted_tripling<T>(A, P1, P2, Q, T{1}, T{1}, mul);
    auto minus = shifted_tripling<T>(A, P1, P2, Q, T{-1}, T{-1}, mul);
    for (std::size_t i = 0; i < plus.full1.size(); ++i) plus.full1[i] = half * (plus.full1[i] + minus.full1[i]);
    for (std::size_t i = 0; i < plus.full2.size(); ++i) plus.full2[i] = half * (plus.full2[i] + minus.full2[i]);
    return plus;
}

// Exact check of the identity as a bilinear map over Z[eps, 1/eps]: for every
// pair of basis inputs, the constant term of each output must equal the target
// and no negative power of eps may remain.  Returns the number of failures.
constexpr std::size_t tripling_violations(std::size_t a, std::size_t h) {
    const std::size_t nr = 2 * h + (h + a - 1);  // P1 | P2 | Q, concatenated
    std::size_t bad = 0;
    for (std::size_t i = 0; i < a; ++i)
        for (std::size_t j = 0; j < nr; ++j) {
            std::vector<EpsPoly> A(a), P1(h), P2(h), Q(h + a - 1);
            A[i] = 1;
            if (j < h) P1[j] = 1;
            else if (j < 2 * h) P2[j - h] = 1;
            else Q[j - 2 * h] = 1;

            auto r = shifted_tripling<EpsPoly>(A, P1, P2, Q, EpsPoly::eps_pow(1), EpsPoly::eps_pow(-1),
                                               [](auto x, auto y) { return schoolbook(x, y); });

            auto check = [&](const std::vector<EpsPoly>& out, auto expected) {
                for (std::size_t t = 0; t < out.size(); ++t) {
                    if (out[t][0] != expected(t)) ++bad;
                    for (int e = -EpsPoly::Lo; e < 0; ++e)
                        if (out[t][e] != 0) ++bad;
                }
            };
            // Targets: (A P1)_t = [t = i + j], (A P2)_t likewise, and the middle
            // product mid_t = (A Q)_(a-1+t) = [a - 1 + t = i + q].
            check(r.full1, [&](std::size_t t) { return j < h && t == i + j ? 1 : 0; });
            check(r.full2, [&](std::size_t t) { return j >= h && j < 2 * h && t == i + (j - h) ? 1 : 0; });
            check(r.mid, [&](std::size_t t) { return j >= 2 * h && a - 1 + t == i + (j - 2 * h) ? 1 : 0; });
        }
    return bad;
}

}  // namespace fmm
