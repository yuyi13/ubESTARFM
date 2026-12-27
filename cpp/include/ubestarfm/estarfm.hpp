// File: estarfm.hpp
// Objective: Similar-pixel search and prediction of ESTARFM (Zhu et al.,
//   2010) and of ubESTARFM (Yu et al., 2023), which adds the local bias
//   correction.
// Author: Yi Yu (with assistance from Claude)
// Created: 2026-12-27
// Last updated: 2026-12-27
// Notes: Header-only C++17. Both methods train on two dates with a fine and
//   a coarse image each. ESTARFM follows the single-band branch of the code
//   that Zhu released on 27 July 2018; ubESTARFM follows the R code of the
//   2023 release (legacy/ubESTARFM.R). docs/algorithms.md compares the three
//   methods of the package with their sources.

#ifndef UBESTARFM_ESTARFM_HPP
#define UBESTARFM_ESTARFM_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "common.hpp"
#include "stats.hpp"

namespace ubestarfm {

// Largest window radius: the number of pixels of the window, (2 r + 1)^2,
// has to fit into an int.
constexpr int kMaxWindowRadius = 23169;

// Bytes of the packed mask of one pixel: one bit per pixel of the window.
inline int mask_bytes(int window_radius) {
  if (window_radius < 1 || window_radius > kMaxWindowRadius) {
    throw std::invalid_argument("window_radius must lie between 1 and 23169.");
  }
  const int side = 2 * window_radius + 1;
  return (side * side + 7) / 8;
}

// Bit of the window pixel at (delta_row, delta_col) from the centre.
inline int mask_bit(int delta_row, int delta_col, int window_radius) {
  const int side = 2 * window_radius + 1;
  return (delta_col + window_radius) * side + (delta_row + window_radius);
}

// Similar pixels of every pixel, packed into bits. A pixel of the window is
// similar to the central pixel when both are valid on the training dates and
// their fine values differ by less than the threshold on both dates.
//   masks: nrow * ncol * mask_bytes(window_radius) bytes, row-major by pixel.
//   thresholds: n_patches x 2 (first date, second date), see common.hpp.
inline void similar_pixel_masks(
    const double* fine_1,
    const double* fine_2,
    const unsigned char* valid,
    int nrow,
    int ncol,
    int window_radius,
    int patch_size,
    const double* thresholds,
    unsigned char* masks,
    int workers) {
  const int bytes = mask_bytes(window_radius);
  const int patches_per_row = patch_count(ncol, patch_size);
  std::fill(masks, masks + static_cast<std::size_t>(nrow) * ncol * bytes, 0);

  parallel_for(static_cast<std::size_t>(nrow), workers, [&](std::size_t row_index) {
    const int row = static_cast<int>(row_index);
    const int row_start = std::max(0, row - window_radius);
    const int row_end = std::min(nrow - 1, row + window_radius);
    for (int col = 0; col < ncol; ++col) {
      const std::size_t cell = static_cast<std::size_t>(row) * ncol + col;
      if (!valid[cell]) {
        continue;
      }
      const int patch = patch_index(row, col, patch_size, patches_per_row);
      const double threshold_1 = thresholds[static_cast<std::size_t>(patch) * 2];
      const double threshold_2 = thresholds[static_cast<std::size_t>(patch) * 2 + 1];
      const double centre_1 = fine_1[cell];
      const double centre_2 = fine_2[cell];
      unsigned char* mask = masks + cell * bytes;
      const int col_start = std::max(0, col - window_radius);
      const int col_end = std::min(ncol - 1, col + window_radius);
      for (int other_row = row_start; other_row <= row_end; ++other_row) {
        const std::size_t line = static_cast<std::size_t>(other_row) * ncol;
        for (int other_col = col_start; other_col <= col_end; ++other_col) {
          const std::size_t other = line + other_col;
          if (!valid[other]) {
            continue;
          }
          if (std::abs(fine_1[other] - centre_1) < threshold_1 &&
              std::abs(fine_2[other] - centre_2) < threshold_2) {
            const int bit = mask_bit(other_row - row, other_col - col, window_radius);
            mask[bit / 8] = static_cast<unsigned char>(mask[bit / 8] | (1u << (bit % 8)));
          }
        }
      }
    }
  });
}

struct EstarfmOptions {
  int window_radius = 25;
  // ubESTARFM: shift the fine values so that their mean over the similar
  // pixels equals the mean of the coarse values at the same places.
  bool bias_correction = true;
  // ESTARFM: estimate the conversion coefficient by regressing the fine on
  // the coarse values of the similar pixels. Without it the coefficient is 1.
  bool regression = false;
  // ESTARFM: the regression is used only when the mean coarse value of the
  // similar pixels changed by at least this much between the training dates.
  double min_coarse_change = 0.0;
  // How an abnormal similarity is replaced by 0.5.
  //   0: a value outside [-1, 1] or not a number (ubESTARFM; the 2023
  //      release replaced a value outside [-1, 1] and passed a value that
  //      is not a number on to the prediction).
  //   1: a value that is not a number (ESTARFM, code of 27 July 2018).
  int similarity_rule = 0;
  // A prediction at or beyond these bounds is replaced by the weighted mean
  // of the fine values of the similar pixels.
  double value_min = 0.0;
  double value_max = 0.0;
};

// Predict every target date.
//   valid: 1 where the four training images are finite.
//   masks: packed similar pixels from similar_pixel_masks().
//   targets: n_targets images, one after another.
//   out: n_targets images; a pixel without a prediction holds a missing value.
inline void estarfm_predict(
    const double* fine_1,
    const double* fine_2,
    const double* coarse_1,
    const double* coarse_2,
    const unsigned char* valid,
    const unsigned char* masks,
    int nrow,
    int ncol,
    const double* targets,
    int n_targets,
    const EstarfmOptions& options,
    double* out,
    int workers) {
  const int radius = options.window_radius;
  const int side = 2 * radius + 1;
  const int bytes = mask_bytes(radius);
  const std::size_t n_cells = static_cast<std::size_t>(nrow) * ncol;
  std::fill(out, out + n_cells * static_cast<std::size_t>(n_targets), missing_value());

  parallel_for(static_cast<std::size_t>(nrow), workers, [&](std::size_t row_index) {
    const int row = static_cast<int>(row_index);
    const int row_start = std::max(0, row - radius);
    const int row_end = std::min(nrow - 1, row + radius);

    // Similar pixels of the central pixel (all targets), then those that are
    // also valid on the target date.
    std::vector<std::size_t> similar;
    std::vector<double> similar_distance;
    std::vector<std::size_t> candidates;
    std::vector<double> distance;
    std::vector<double> inverse;
    similar.reserve(static_cast<std::size_t>(side) * side);
    similar_distance.reserve(similar.capacity());
    candidates.reserve(similar.capacity());
    distance.reserve(similar.capacity());
    inverse.reserve(similar.capacity());

    for (int col = 0; col < ncol; ++col) {
      const std::size_t cell = static_cast<std::size_t>(row) * ncol + col;
      if (!valid[cell]) {
        continue;
      }
      const int col_start = std::max(0, col - radius);
      const int col_end = std::min(ncol - 1, col + radius);

      // Decode the mask once, in the order of the published code (column by
      // column of the window).
      similar.clear();
      similar_distance.clear();
      const unsigned char* mask = masks + cell * bytes;
      for (int delta_col = col_start - col; delta_col <= col_end - col; ++delta_col) {
        for (int delta_row = row_start - row; delta_row <= row_end - row; ++delta_row) {
          const int bit = mask_bit(delta_row, delta_col, radius);
          if ((mask[bit / 8] & (1u << (bit % 8))) == 0) {
            continue;
          }
          similar.push_back(
              static_cast<std::size_t>(row + delta_row) * ncol + (col + delta_col));
          similar_distance.push_back(
              1.0 + std::sqrt(static_cast<double>(delta_col * delta_col + delta_row * delta_row)) /
                        radius);
        }
      }

      for (int target_index = 0; target_index < n_targets; ++target_index) {
        const double* target = targets + n_cells * static_cast<std::size_t>(target_index);
        if (!std::isfinite(target[cell])) {
          continue;
        }

        // Means over every pixel of the window that is valid on all five
        // images: they set the temporal weights and serve the fallback.
        double target_sum = 0.0;
        double coarse_1_sum = 0.0;
        double coarse_2_sum = 0.0;
        double fine_1_sum = 0.0;
        double fine_2_sum = 0.0;
        long long window_count = 0;
        for (int other_col = col_start; other_col <= col_end; ++other_col) {
          for (int other_row = row_start; other_row <= row_end; ++other_row) {
            const std::size_t other = static_cast<std::size_t>(other_row) * ncol + other_col;
            if (!valid[other] || !std::isfinite(target[other])) {
              continue;
            }
            target_sum += target[other];
            coarse_1_sum += coarse_1[other];
            coarse_2_sum += coarse_2[other];
            fine_1_sum += fine_1[other];
            fine_2_sum += fine_2[other];
            ++window_count;
          }
        }
        const double window_n = static_cast<double>(window_count);
        const double mean_target = target_sum / window_n;
        const double mean_coarse_1 = coarse_1_sum / window_n;
        const double mean_coarse_2 = coarse_2_sum / window_n;

        candidates.clear();
        distance.clear();
        for (std::size_t i = 0; i < similar.size(); ++i) {
          if (std::isfinite(target[similar[i]])) {
            candidates.push_back(similar[i]);
            distance.push_back(similar_distance[i]);
          }
        }
        const std::size_t n = candidates.size();
        double prediction;

        if (n > 5) {
          double fine_mean_1 = 0.0;
          double fine_mean_2 = 0.0;
          double coarse_mean_1 = 0.0;
          double coarse_mean_2 = 0.0;
          for (std::size_t i = 0; i < n; ++i) {
            const std::size_t other = candidates[i];
            fine_mean_1 += fine_1[other];
            fine_mean_2 += fine_2[other];
            coarse_mean_1 += coarse_1[other];
            coarse_mean_2 += coarse_2[other];
          }
          const double count = static_cast<double>(n);
          fine_mean_1 /= count;
          fine_mean_2 /= count;
          coarse_mean_1 /= count;
          coarse_mean_2 /= count;

          // Local bias correction of ubESTARFM.
          double bias_1 = 0.0;
          double bias_2 = 0.0;
          if (options.bias_correction) {
            bias_1 = -fine_mean_1 + coarse_mean_1;
            bias_2 = -fine_mean_2 + coarse_mean_2;
          }
          const double fine_pixel_1 = fine_1[cell] + bias_1;
          const double fine_pixel_2 = fine_2[cell] + bias_2;

          // Conversion coefficient of ESTARFM: slope of the fine against the
          // coarse values of the similar pixels on both training dates. It is
          // accepted when the regression is significant (p <= 0.05) and the
          // slope lies in (0, 5].
          double conversion = 1.0;
          if (options.regression &&
              std::abs(coarse_mean_1 - coarse_mean_2) >= options.min_coarse_change) {
            const double mean_x = 0.5 * (coarse_mean_1 + coarse_mean_2);
            const double mean_y = 0.5 * (fine_mean_1 + fine_mean_2);
            double sxx = 0.0;
            double sxy = 0.0;
            double syy = 0.0;
            for (std::size_t i = 0; i < n; ++i) {
              const std::size_t other = candidates[i];
              const double x_1 = coarse_1[other] - mean_x;
              const double y_1 = fine_1[other] - mean_y;
              const double x_2 = coarse_2[other] - mean_x;
              const double y_2 = fine_2[other] - mean_y;
              sxx += x_1 * x_1 + x_2 * x_2;
              sxy += x_1 * y_1 + x_2 * y_2;
              syy += y_1 * y_1 + y_2 * y_2;
            }
            if (sxx > 0.0 && syy > 0.0) {
              const double slope = sxy / sxx;
              const double dof = 2.0 * count - 2.0;
              const double explained = slope * sxy;
              const double residual = std::max(0.0, syy - explained);
              const double f_value = residual > 0.0
                                         ? explained / (residual / dof)
                                         : std::numeric_limits<double>::infinity();
              const double p_value = f_upper_tail(f_value, 1.0, dof);
              if (p_value <= 0.05 && slope > 0.0 && slope <= 5.0) {
                conversion = slope;
              }
            }
          }

          // Weight of every similar pixel: similarity between the fine and
          // the coarse values, combined with the distance from the centre.
          inverse.resize(n);
          double inverse_sum = 0.0;
          for (std::size_t i = 0; i < n; ++i) {
            const std::size_t other = candidates[i];
            const double f_1 = fine_1[other] + bias_1;
            const double f_2 = fine_2[other] + bias_2;
            const double c_1 = coarse_1[other];
            const double c_2 = coarse_2[other];
            double similarity =
                1.0 - 0.5 * (std::abs((f_1 - c_1) / (f_1 + c_1)) +
                             std::abs((f_2 - c_2) / (f_2 + c_2)));
            if (options.similarity_rule == 0) {
              if (!(similarity >= -1.0 && similarity <= 1.0)) {
                similarity = 0.5;
              }
            } else if (std::isnan(similarity)) {
              similarity = 0.5;
            }
            const double combined = (1.0 - similarity) * distance[i] + 1e-7;
            inverse[i] = 1.0 / combined;
            inverse_sum += inverse[i];
          }

          // Temporal weights: the training date whose coarse image is closer
          // to the target date counts more.
          const double difference_1 = std::abs(mean_target - mean_coarse_1) + 1e-10;
          const double difference_2 = std::abs(mean_target - mean_coarse_2) + 1e-10;
          const double inverse_1 = 1.0 / difference_1;
          const double inverse_2 = 1.0 / difference_2;
          const double temporal_1 = inverse_1 / (inverse_1 + inverse_2);
          const double temporal_2 = 1.0 - temporal_1;

          double change_1 = 0.0;
          double change_2 = 0.0;
          double fallback_1 = 0.0;
          double fallback_2 = 0.0;
          for (std::size_t i = 0; i < n; ++i) {
            const std::size_t other = candidates[i];
            const double weight = inverse[i] / inverse_sum;
            change_1 += weight * conversion * (target[other] - coarse_1[other]);
            change_2 += weight * conversion * (target[other] - coarse_2[other]);
            fallback_1 += weight * (fine_1[other] + bias_1);
            fallback_2 += weight * (fine_2[other] + bias_2);
          }

          prediction = temporal_1 * (fine_pixel_1 + change_1) +
                       temporal_2 * (fine_pixel_2 + change_2);
          if (prediction <= options.value_min || prediction >= options.value_max) {
            prediction = temporal_1 * fallback_1 + temporal_2 * fallback_2;
          }
        } else {
          // Too few similar pixels: the mean change of the whole window is
          // added to the central pixel.
          double fine_pixel_1 = fine_1[cell];
          double fine_pixel_2 = fine_2[cell];
          if (options.bias_correction) {
            fine_pixel_1 = fine_pixel_1 - fine_1_sum / window_n + mean_coarse_1;
            fine_pixel_2 = fine_pixel_2 - fine_2_sum / window_n + mean_coarse_2;
          }
          const double difference_1 = mean_target - mean_coarse_1 + 1e-10;
          const double difference_2 = mean_target - mean_coarse_2 + 1e-10;
          const double inverse_1 = 1.0 / std::abs(difference_1);
          const double inverse_2 = 1.0 / std::abs(difference_2);
          const double temporal_1 = inverse_1 / (inverse_1 + inverse_2);
          const double temporal_2 = 1.0 - temporal_1;
          prediction = temporal_1 * (fine_pixel_1 + difference_1) +
                       temporal_2 * (fine_pixel_2 + difference_2);
        }

        out[n_cells * static_cast<std::size_t>(target_index) + cell] = prediction;
      }
    }
  });
}

}  // namespace ubestarfm

#endif  // UBESTARFM_ESTARFM_HPP
