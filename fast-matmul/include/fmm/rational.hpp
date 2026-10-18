#pragma once
// Exact rational arithmetic for compile-time verification of bilinear schemes.
// Overflow is not checked; the coefficients involved are small.

#include <cstdint>
#include <numeric>

namespace fmm {

struct Rational {
    std::int64_t num = 0;
    std::int64_t den = 1;

    constexpr Rational() = default;
    constexpr Rational(std::int64_t n) : num(n), den(1) {}
    constexpr Rational(std::int64_t n, std::int64_t d) : num(n), den(d) { normalise(); }

    constexpr void normalise() {
        if (den < 0) { num = -num; den = -den; }
        const std::int64_t g = std::gcd(num < 0 ? -num : num, den);
        if (g > 1) { num /= g; den /= g; }
    }

    friend constexpr Rational operator+(Rational a, Rational b) {
        return {a.num * b.den + b.num * a.den, a.den * b.den};
    }
    friend constexpr Rational operator-(Rational a, Rational b) {
        return {a.num * b.den - b.num * a.den, a.den * b.den};
    }
    friend constexpr Rational operator-(Rational a) { return {-a.num, a.den}; }
    friend constexpr Rational operator*(Rational a, Rational b) {
        return {a.num * b.num, a.den * b.den};
    }
    friend constexpr Rational operator/(Rational a, Rational b) {
        return {a.num * b.den, a.den * b.num};
    }
    constexpr Rational& operator+=(Rational b) { return *this = *this + b; }
    constexpr Rational& operator-=(Rational b) { return *this = *this - b; }
    constexpr Rational& operator*=(Rational b) { return *this = *this * b; }

    friend constexpr bool operator==(const Rational&, const Rational&) = default;

    constexpr bool is_zero() const { return num == 0; }
    constexpr double to_double() const { return static_cast<double>(num) / static_cast<double>(den); }
};

}  // namespace fmm
