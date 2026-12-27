// File: gapfill.hpp
// Objective: Fill missing values of an image time series, pixel by pixel:
//   linear interpolation in time and a Savitzky-Golay filter.
// Author: Yi Yu (with assistance from Claude)
// Created: 2026-12-27
// Last updated: 2026-12-27
// Notes: Header-only C++17. The linear rule is that of `imginterp` in the
//   ImageFusion library (Hochschule Bochum, BSD-3-Clause), which the paper
//   of 2023 used before the fusion. A series is stored image by image:
//   values[time * n_cells + cell].

#ifndef UBESTARFM_GAPFILL_HPP
#define UBESTARFM_GAPFILL_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "common.hpp"

namespace ubestarfm {

namespace detail {

// Fill the gaps of one series y(t) in place, by linear interpolation between
// the nearest observation before and after. An observation further than
// `limit` from the gap is not used; an observation exactly `limit` away is
// used, also when its distance carries the rounding of a time axis in
// fractions, such as hours given in days. With an observation on one side
// only, the gap takes its value when `one_sided` is true.
inline void interpolate_series(
    const std::vector<double>& observed,
    const double* times,
    double limit,
    bool one_sided,
    std::vector<int>& before,
    std::vector<double>& filled) {
  const int n = static_cast<int>(observed.size());
  const double reach = limit + 1e-9 * std::abs(limit);
  int last = -1;
  for (int t = 0; t < n; ++t) {
    if (std::isfinite(observed[t])) {
      last = t;
    }
    before[t] = last;
  }
  int next = -1;
  for (int t = n - 1; t >= 0; --t) {
    if (std::isfinite(observed[t])) {
      next = t;
      filled[t] = observed[t];
      continue;
    }
    int left = before[t];
    int right = next;
    if (left >= 0 && times[t] - times[left] > reach) {
      left = -1;
    }
    if (right >= 0 && times[right] - times[t] > reach) {
      right = -1;
    }
    if (left >= 0 && right >= 0) {
      filled[t] = (times[t] - times[left]) * (observed[right] - observed[left]) /
                      (times[right] - times[left]) +
                  observed[left];
    } else if (one_sided && left >= 0) {
      filled[t] = observed[left];
    } else if (one_sided && right >= 0) {
      filled[t] = observed[right];
    } else {
      filled[t] = missing_value();
    }
  }
}

// Number of cells that one task handles.
constexpr std::size_t kCellsPerTask = 4096;

}  // namespace detail

// Linear interpolation in time.
//   values: n_time images; times: their positions on the time axis, strictly
//   increasing; out: n_time images, with the observations unchanged.
inline void fill_linear(
    const double* values,
    int n_time,
    std::size_t n_cells,
    const double* times,
    double limit,
    bool one_sided,
    double* out,
    int workers) {
  const std::size_t tasks = (n_cells + detail::kCellsPerTask - 1) / detail::kCellsPerTask;
  parallel_for(tasks, workers, [&](std::size_t task) {
    std::vector<double> observed(static_cast<std::size_t>(n_time));
    std::vector<double> filled(static_cast<std::size_t>(n_time));
    std::vector<int> before(static_cast<std::size_t>(n_time));
    const std::size_t first = task * detail::kCellsPerTask;
    const std::size_t last = std::min(n_cells, first + detail::kCellsPerTask);
    for (std::size_t cell = first; cell < last; ++cell) {
      for (int t = 0; t < n_time; ++t) {
        observed[t] = values[static_cast<std::size_t>(t) * n_cells + cell];
      }
      detail::interpolate_series(observed, times, limit, one_sided, before, filled);
      for (int t = 0; t < n_time; ++t) {
        out[static_cast<std::size_t>(t) * n_cells + cell] = filled[t];
      }
    }
  });
}

// Coefficients of the Savitzky-Golay filter: row `position` of the result
// gives the weights that evaluate, at that position of the window, the
// polynomial fitted to the whole window by least squares. The middle row is
// the usual filter; the other rows serve the two ends of a series.
inline std::vector<double> savgol_coefficients(int window_length, int polyorder) {
  if (window_length < 3 || window_length % 2 == 0) {
    throw std::invalid_argument("window_length must be an odd number of at least 3.");
  }
  if (polyorder < 0 || polyorder >= window_length) {
    throw std::invalid_argument("polyorder must be smaller than window_length.");
  }
  const int half = window_length / 2;
  const int terms = polyorder + 1;

  // Design matrix on positions scaled to [-1, 1], which keeps the normal
  // equations well conditioned.
  std::vector<double> design(static_cast<std::size_t>(window_length) * terms);
  for (int j = 0; j < window_length; ++j) {
    const double x = static_cast<double>(j - half) / half;
    double power = 1.0;
    for (int k = 0; k < terms; ++k) {
      design[static_cast<std::size_t>(j) * terms + k] = power;
      power *= x;
    }
  }
  std::vector<double> normal(static_cast<std::size_t>(terms) * terms, 0.0);
  for (int j = 0; j < window_length; ++j) {
    for (int a = 0; a < terms; ++a) {
      for (int b = 0; b < terms; ++b) {
        normal[static_cast<std::size_t>(a) * terms + b] +=
            design[static_cast<std::size_t>(j) * terms + a] *
            design[static_cast<std::size_t>(j) * terms + b];
      }
    }
  }

  std::vector<double> coefficients(static_cast<std::size_t>(window_length) * window_length);
  std::vector<double> matrix(normal.size());
  std::vector<double> rhs(static_cast<std::size_t>(terms));
  for (int position = 0; position < window_length; ++position) {
    // Solve normal * u = (1, x0, x0^2, ...) by Gaussian elimination with
    // partial pivoting.
    matrix = normal;
    const double x0 = static_cast<double>(position - half) / half;
    double power = 1.0;
    for (int k = 0; k < terms; ++k) {
      rhs[k] = power;
      power *= x0;
    }
    for (int pivot = 0; pivot < terms; ++pivot) {
      int best = pivot;
      for (int r = pivot + 1; r < terms; ++r) {
        if (std::abs(matrix[static_cast<std::size_t>(r) * terms + pivot]) >
            std::abs(matrix[static_cast<std::size_t>(best) * terms + pivot])) {
          best = r;
        }
      }
      if (best != pivot) {
        for (int c = 0; c < terms; ++c) {
          std::swap(
              matrix[static_cast<std::size_t>(pivot) * terms + c],
              matrix[static_cast<std::size_t>(best) * terms + c]);
        }
        std::swap(rhs[pivot], rhs[best]);
      }
      const double diagonal = matrix[static_cast<std::size_t>(pivot) * terms + pivot];
      for (int r = pivot + 1; r < terms; ++r) {
        const double factor = matrix[static_cast<std::size_t>(r) * terms + pivot] / diagonal;
        for (int c = pivot; c < terms; ++c) {
          matrix[static_cast<std::size_t>(r) * terms + c] -=
              factor * matrix[static_cast<std::size_t>(pivot) * terms + c];
        }
        rhs[r] -= factor * rhs[pivot];
      }
    }
    for (int r = terms - 1; r >= 0; --r) {
      double sum = rhs[r];
      for (int c = r + 1; c < terms; ++c) {
        sum -= matrix[static_cast<std::size_t>(r) * terms + c] * rhs[c];
      }
      rhs[r] = sum / matrix[static_cast<std::size_t>(r) * terms + r];
    }
    for (int j = 0; j < window_length; ++j) {
      double weight = 0.0;
      for (int k = 0; k < terms; ++k) {
        weight += design[static_cast<std::size_t>(j) * terms + k] * rhs[k];
      }
      coefficients[static_cast<std::size_t>(position) * window_length + j] = weight;
    }
  }
  return coefficients;
}

// Savitzky-Golay filter in time.
//   slots: position of every image on a regular time grid (whole numbers,
//     strictly increasing); a date without an image is an empty slot.
//   The gaps are first interpolated linearly (limit in slots), then the
//   polynomial of `polyorder` is fitted to every window of `window_length`
//   slots. A window that still holds a gap is left as it is.
//   replace_all false: observations stay as they are and gaps take the
//     filtered value. true: every value is replaced by the filtered one.
inline void fill_savgol(
    const double* values,
    int n_time,
    std::size_t n_cells,
    const int* slots,
    int window_length,
    int polyorder,
    double limit,
    bool one_sided,
    bool replace_all,
    double* out,
    int workers) {
  const int n_slots = slots[n_time - 1] + 1;
  const std::vector<double> coefficients = savgol_coefficients(window_length, polyorder);
  const int half = window_length / 2;
  std::vector<double> slot_times(static_cast<std::size_t>(n_slots));
  for (int s = 0; s < n_slots; ++s) {
    slot_times[s] = static_cast<double>(s);
  }

  const std::size_t tasks = (n_cells + detail::kCellsPerTask - 1) / detail::kCellsPerTask;
  parallel_for(tasks, workers, [&](std::size_t task) {
    std::vector<double> observed(static_cast<std::size_t>(n_slots));
    std::vector<double> filled(static_cast<std::size_t>(n_slots));
    std::vector<double> smooth(static_cast<std::size_t>(n_slots));
    std::vector<int> before(static_cast<std::size_t>(n_slots));
    const std::size_t first = task * detail::kCellsPerTask;
    const std::size_t last = std::min(n_cells, first + detail::kCellsPerTask);
    for (std::size_t cell = first; cell < last; ++cell) {
      std::fill(observed.begin(), observed.end(), missing_value());
      for (int t = 0; t < n_time; ++t) {
        observed[slots[t]] = values[static_cast<std::size_t>(t) * n_cells + cell];
      }
      detail::interpolate_series(
          observed, slot_times.data(), limit, one_sided, before, filled);

      std::fill(smooth.begin(), smooth.end(), missing_value());
      if (n_slots >= window_length) {
        // At the two ends the window stays inside the series, and the
        // polynomial is evaluated away from its middle.
        for (int s = 0; s < n_slots; ++s) {
          const int start = std::min(std::max(s - half, 0), n_slots - window_length);
          bool complete = true;
          for (int j = 0; j < window_length; ++j) {
            if (!std::isfinite(filled[start + j])) {
              complete = false;
              break;
            }
          }
          if (!complete) {
            continue;
          }
          const double* weights =
              coefficients.data() + static_cast<std::size_t>(s - start) * window_length;
          double value = 0.0;
          for (int j = 0; j < window_length; ++j) {
            value += weights[j] * filled[start + j];
          }
          smooth[s] = value;
        }
      }

      for (int t = 0; t < n_time; ++t) {
        const int s = slots[t];
        double value;
        if (!replace_all && std::isfinite(observed[s])) {
          value = observed[s];
        } else if (std::isfinite(smooth[s])) {
          value = smooth[s];
        } else {
          value = filled[s];
        }
        out[static_cast<std::size_t>(t) * n_cells + cell] = value;
      }
    }
  });
}

}  // namespace ubestarfm

#endif  // UBESTARFM_GAPFILL_HPP
