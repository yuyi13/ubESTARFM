// File: stats.hpp
// Objective: Significance of a simple linear regression (upper tail of the
//   F distribution), which ESTARFM uses to accept a conversion coefficient.
// Author: Yi Yu (with assistance from Claude)
// Created: 2026-12-27
// Last updated: 2026-12-27
// Notes: Header-only C++17. The functions keep no global state, so that
//   several threads can call them at once (std::lgamma may write a global
//   sign variable).

#ifndef UBESTARFM_STATS_HPP
#define UBESTARFM_STATS_HPP

#include <cmath>
#include <limits>

namespace ubestarfm {

// Natural logarithm of the gamma function for x > 0 (Lanczos approximation,
// g = 7, nine coefficients; relative error near 1e-15).
inline double log_gamma(double x) {
  static const double coefficients[9] = {
      0.99999999999980993,     676.5203681218851,     -1259.1392167224028,
      771.32342877765313,      -176.61502916214059,   12.507343278686905,
      -0.13857109526572012,    9.9843695780195716e-6, 1.5056327351493116e-7};
  const double pi = 3.14159265358979323846;
  if (x < 0.5) {
    // Reflection formula.
    return std::log(pi / std::sin(pi * x)) - log_gamma(1.0 - x);
  }
  x -= 1.0;
  double series = coefficients[0];
  for (int i = 1; i < 9; ++i) {
    series += coefficients[i] / (x + static_cast<double>(i));
  }
  const double t = x + 7.5;
  return 0.5 * std::log(2.0 * pi) + (x + 0.5) * std::log(t) - t + std::log(series);
}

// Continued fraction of the incomplete beta function (modified Lentz method).
inline double beta_continued_fraction(double a, double b, double x) {
  const double tiny = 1e-300;
  const double epsilon = 1e-15;
  const double qab = a + b;
  const double qap = a + 1.0;
  const double qam = a - 1.0;
  double c = 1.0;
  double d = 1.0 - qab * x / qap;
  if (std::abs(d) < tiny) {
    d = tiny;
  }
  d = 1.0 / d;
  double h = d;
  for (int m = 1; m <= 10000; ++m) {
    const double m2 = 2.0 * m;
    double aa = m * (b - m) * x / ((qam + m2) * (a + m2));
    d = 1.0 + aa * d;
    if (std::abs(d) < tiny) {
      d = tiny;
    }
    c = 1.0 + aa / c;
    if (std::abs(c) < tiny) {
      c = tiny;
    }
    d = 1.0 / d;
    h *= d * c;
    aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
    d = 1.0 + aa * d;
    if (std::abs(d) < tiny) {
      d = tiny;
    }
    c = 1.0 + aa / c;
    if (std::abs(c) < tiny) {
      c = tiny;
    }
    d = 1.0 / d;
    const double delta = d * c;
    h *= delta;
    if (std::abs(delta - 1.0) < epsilon) {
      break;
    }
  }
  return h;
}

// Regularised incomplete beta function I_x(a, b) for a, b > 0. `y` is 1 - x,
// which the caller forms without a subtraction, so that it keeps its digits
// where x lies close to 1.
inline double incomplete_beta(double a, double b, double x, double y) {
  if (!(x > 0.0)) {
    return 0.0;
  }
  if (!(y > 0.0)) {
    return 1.0;
  }
  // The logarithm of the larger of x and y comes from the smaller one.
  const double log_x = y < x ? std::log1p(-y) : std::log(x);
  const double log_y = x < y ? std::log1p(-x) : std::log(y);
  const double log_front =
      log_gamma(a + b) - log_gamma(a) - log_gamma(b) + a * log_x + b * log_y;
  const double front = std::exp(log_front);
  if (x < (a + 1.0) / (a + b + 2.0)) {
    return front * beta_continued_fraction(a, b, x) / a;
  }
  return 1.0 - front * beta_continued_fraction(b, a, y) / b;
}

inline double incomplete_beta(double a, double b, double x) {
  return incomplete_beta(a, b, x, 1.0 - x);
}

// Probability that an F variable with (dof_1, dof_2) degrees of freedom
// exceeds `f`: the p-value of the F test of a regression.
inline double f_upper_tail(double f, double dof_1, double dof_2) {
  if (std::isnan(f)) {
    return std::numeric_limits<double>::quiet_NaN();
  }
  if (f <= 0.0) {
    return 1.0;
  }
  if (std::isinf(f)) {
    return 0.0;
  }
  const double total = dof_2 + dof_1 * f;
  return incomplete_beta(0.5 * dof_2, 0.5 * dof_1, dof_2 / total, dof_1 * f / total);
}

}  // namespace ubestarfm

#endif  // UBESTARFM_STATS_HPP
