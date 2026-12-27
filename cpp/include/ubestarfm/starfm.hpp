// File: starfm.hpp
// Objective: Prediction of STARFM (Gao et al., 2006) from one or two pairs
//   of a fine and a coarse image.
// Author: Yi Yu (with assistance from Claude)
// Created: 2026-12-27
// Last updated: 2026-12-27
// Notes: Header-only C++17. The weights and the filter follow the behaviour
//   of the reference implementation of the USDA as documented by the
//   ImageFusion library (Hochschule Bochum, BSD-3-Clause), whose results the
//   tests reproduce. docs/algorithms.md lists every choice.

#ifndef UBESTARFM_STARFM_HPP
#define UBESTARFM_STARFM_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>

#include "common.hpp"

namespace ubestarfm {

struct StarfmOptions {
  int window_radius = 25;
  // true: a candidate needs a smaller spectral and a smaller temporal
  //   difference than the central pixel (as the article states).
  // false: one of the two is enough (as the reference implementation does).
  bool strict = false;
  // Whether the temporal difference enters the weight. The reference
  // implementation uses it with two pairs and leaves it out with one.
  bool temporal_weight = false;
  // Uncertainty of the fine and of the coarse values, in data units.
  double fine_uncertainty = 0.0;
  double coarse_uncertainty = 0.0;
  // Factor that brings a difference in data units to the scale of 0-10000,
  // for which the weights of the reference implementation were written.
  double scale = 1.0;
};

// Predict every target date.
//   fine, coarse: n_pairs images each (n_pairs is 1 or 2).
//   valid: 1 where every training image is finite.
//   thresholds: n_patches x n_pairs, see similarity_thresholds().
//   targets, out: n_targets images, one after another.
inline void starfm_predict(
    const double* const* fine,
    const double* const* coarse,
    int n_pairs,
    const unsigned char* valid,
    const double* thresholds,
    int patch_size,
    int nrow,
    int ncol,
    const double* targets,
    int n_targets,
    const StarfmOptions& options,
    double* out,
    int workers) {
  const int radius = options.window_radius;
  const std::size_t n_cells = static_cast<std::size_t>(nrow) * ncol;
  const int patches_per_row = patch_count(ncol, patch_size);
  const double scale = options.scale;

  // Uncertainty of a temporal difference (two coarse values), of a spectral
  // difference (a fine and a coarse value) and of both together.
  const double sigma_temporal = std::sqrt(2.0) * options.coarse_uncertainty * scale;
  const double sigma_spectral =
      std::sqrt(options.fine_uncertainty * options.fine_uncertainty +
                options.coarse_uncertainty * options.coarse_uncertainty) *
      scale;
  const double sigma_combined =
      std::sqrt(sigma_spectral * sigma_spectral + sigma_temporal * sigma_temporal);
  const double half_window = radius + 0.5;

  std::fill(out, out + n_cells * static_cast<std::size_t>(n_targets), missing_value());

  parallel_for(static_cast<std::size_t>(nrow), workers, [&](std::size_t row_index) {
    const int row = static_cast<int>(row_index);
    const int row_start = std::max(0, row - radius);
    const int row_end = std::min(nrow - 1, row + radius);

    for (int col = 0; col < ncol; ++col) {
      const std::size_t cell = static_cast<std::size_t>(row) * ncol + col;
      if (!valid[cell]) {
        continue;
      }
      const int col_start = std::max(0, col - radius);
      const int col_end = std::min(ncol - 1, col + radius);
      const int patch = patch_index(row, col, patch_size, patches_per_row);

      for (int target_index = 0; target_index < n_targets; ++target_index) {
        const double* target = targets + n_cells * static_cast<std::size_t>(target_index);
        if (!std::isfinite(target[cell])) {
          continue;
        }

        // Differences of the central pixel, widened by the uncertainty. With
        // two pairs the smaller one is the limit.
        double temporal_limit = 0.0;
        double spectral_limit = 0.0;
        for (int pair = 0; pair < n_pairs; ++pair) {
          const double temporal =
              std::abs(coarse[pair][cell] - target[cell]) * scale + sigma_temporal;
          const double spectral =
              std::abs(fine[pair][cell] - coarse[pair][cell]) * scale + sigma_spectral;
          temporal_limit = pair == 0 ? temporal : std::min(temporal_limit, temporal);
          spectral_limit = pair == 0 ? spectral : std::min(spectral_limit, spectral);
        }

        bool has_candidate = false;
        double weight_sum = 0.0;
        double weighted_sum = 0.0;
        for (int pair = 0; pair < n_pairs; ++pair) {
          const double* fine_k = fine[pair];
          const double* coarse_k = coarse[pair];
          const double tolerance =
              thresholds[static_cast<std::size_t>(patch) * n_pairs + pair];
          const double centre = fine_k[cell];

          for (int other_row = row_start; other_row <= row_end; ++other_row) {
            const std::size_t line = static_cast<std::size_t>(other_row) * ncol;
            for (int other_col = col_start; other_col <= col_end; ++other_col) {
              const std::size_t other = line + other_col;
              if (!valid[other] || !std::isfinite(target[other])) {
                continue;
              }
              // Similar pixel: its fine value is close to that of the centre.
              if (!(std::abs(centre - fine_k[other]) < tolerance)) {
                continue;
              }
              double temporal = std::abs(coarse_k[other] - target[other]) * scale;
              const double spectral = std::abs(fine_k[other] - coarse_k[other]) * scale;
              const bool worse_temporal = temporal >= temporal_limit;
              const bool worse_spectral = spectral >= spectral_limit;
              if (options.strict ? (worse_temporal || worse_spectral)
                                 : (worse_temporal && worse_spectral)) {
                continue;
              }
              has_candidate = true;

              if (!options.temporal_weight) {
                temporal = 0.0;
              }
              const double delta_row = static_cast<double>(other_row - row);
              const double delta_col = static_cast<double>(other_col - col);
              const double distance =
                  1.0 + std::sqrt(delta_row * delta_row + delta_col * delta_col) / half_window;
              // Differences within the uncertainty all count the same.
              const double product = (1.0 + temporal) * (1.0 + spectral);
              const double weight = product >= sigma_combined ? 1.0 / (distance * product) : 1.0;

              // Fine value of the pair plus the change of the coarse value.
              const double local = fine_k[other] + target[other] - coarse_k[other];
              weight_sum += weight;
              weighted_sum += weight * local;
            }
          }
        }

        double prediction;
        if (has_candidate) {
          prediction = weighted_sum / weight_sum;
        } else {
          // No similar pixel: the change of the central pixel itself.
          prediction = 0.0;
          for (int pair = 0; pair < n_pairs; ++pair) {
            prediction += fine[pair][cell] + target[cell] - coarse[pair][cell];
          }
          prediction /= static_cast<double>(n_pairs);
        }
        out[n_cells * static_cast<std::size_t>(target_index) + cell] = prediction;
      }
    }
  });
}

}  // namespace ubestarfm

#endif  // UBESTARFM_STARFM_HPP
