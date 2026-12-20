#pragma once
// A double that counts the arithmetic performed on it.  Products of two
// counted values, additions and subtractions, and scalings by a constant
// coefficient of a scheme are counted separately.  Negation and copies are free.

#include <cstddef>

#include "fmm/matmul.hpp"

namespace fmm::test {

struct OpCount {
    std::size_t mul = 0, add = 0, scale = 0;
};
inline OpCount ops;

struct Counted {
    double v = 0;
    Counted() = default;
    explicit Counted(double x) : v(x) {}

    friend Counted operator*(Counted a, Counted b) { ++ops.mul; return Counted{a.v * b.v}; }
    friend Counted operator+(Counted a, Counted b) { ++ops.add; return Counted{a.v + b.v}; }
    friend Counted operator-(Counted a, Counted b) { ++ops.add; return Counted{a.v - b.v}; }
    friend Counted operator-(Counted a) { return Counted{-a.v}; }
    Counted& operator+=(Counted b) { ++ops.add; v += b.v; return *this; }
    Counted& operator-=(Counted b) { ++ops.add; v -= b.v; return *this; }
};

struct CountedCoefficient {
    double q;
    friend Counted operator*(CountedCoefficient c, Counted x) { ++ops.scale; return Counted{c.q * x.v}; }
};

}  // namespace fmm::test

template <>
struct fmm::coefficient<fmm::test::Counted> {
    static fmm::test::CountedCoefficient make(const fmm::Rational& q) { return {q.to_double()}; }
};
