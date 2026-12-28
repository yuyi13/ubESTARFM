// File: kernel.cpp
// Objective: Bind the C++ kernel (src/ubestarfm) to R.
// Author: Yi Yu (with assistance from Claude)
// Created: 2026-12-27
// Last updated: 2026-12-28
// Notes: The headers in src/ubestarfm are copies of cpp/include/ubestarfm at
//   the root of the repository; r/sync_kernel.py keeps them current.
//   Every image arrives as a vector in row-major order (as.vector(t(matrix)))
//   and results return in the same order. The kernel runs on its own threads
//   and calls no function of R.

#include <cstddef>
#include <vector>

#include <Rcpp.h>
#include <R_ext/Rdynload.h>

#include "ubestarfm/ubestarfm.hpp"

namespace {

std::size_t cell_count(int nrow, int ncol) {
  return static_cast<std::size_t>(nrow) * static_cast<std::size_t>(ncol);
}

// Pointers to the images of one vector that holds them one after another.
std::vector<const double*> image_pointers(
    const Rcpp::NumericVector& images, int n_images, std::size_t n_cells) {
  if (static_cast<std::size_t>(images.size()) != n_cells * static_cast<std::size_t>(n_images)) {
    Rcpp::stop("The images do not match the given dimensions.");
  }
  std::vector<const double*> pointers(static_cast<std::size_t>(n_images));
  for (int i = 0; i < n_images; ++i) {
    pointers[i] = images.begin() + n_cells * static_cast<std::size_t>(i);
  }
  return pointers;
}

}  // namespace

// Thresholds, validity and (for ESTARFM and ubESTARFM) the similar pixels.
// references: fine_1, fine_2, coarse_1, coarse_2, or fine_1, coarse_1.
// [[Rcpp::export]]
Rcpp::List ubestarfm_train_cpp(
    const Rcpp::NumericVector& references,
    int n_images,
    int nrow,
    int ncol,
    int window_radius,
    int patch_size,
    double n_classes,
    bool sample_sd,
    bool make_masks,
    int workers) {
  if (n_images != 2 && n_images != 4) {
    Rcpp::stop("The references must hold one or two pairs of images.");
  }
  const int n_pairs = n_images / 2;
  const std::size_t n_cells = cell_count(nrow, ncol);
  const std::vector<const double*> images = image_pointers(references, n_images, n_cells);
  // The fine images come first.
  const std::vector<const double*> fine(images.begin(), images.begin() + n_pairs);

  std::vector<unsigned char> valid(n_cells);
  ubestarfm::joint_validity(images.data(), n_images, n_cells, valid.data());

  const int n_patches = ubestarfm::patch_count(nrow, patch_size) *
                        ubestarfm::patch_count(ncol, patch_size);
  std::vector<double> thresholds(static_cast<std::size_t>(n_patches) * n_pairs);
  ubestarfm::similarity_thresholds(
      fine.data(), n_pairs, nrow, ncol, patch_size, n_classes, sample_sd, thresholds.data());

  const int bytes = ubestarfm::mask_bytes(window_radius);
  Rcpp::RawVector masks(
      make_masks ? static_cast<R_xlen_t>(n_cells) * bytes : static_cast<R_xlen_t>(0));
  if (make_masks) {
    if (n_pairs != 2) {
      Rcpp::stop("The similar pixels need two pairs of images.");
    }
    ubestarfm::similar_pixel_masks(
        images[0], images[1], valid.data(), nrow, ncol, window_radius, patch_size,
        thresholds.data(), RAW(masks), workers);
  }

  // One row per patch and one column per pair.
  Rcpp::NumericMatrix threshold_matrix(n_patches, n_pairs);
  for (int patch = 0; patch < n_patches; ++patch) {
    for (int pair = 0; pair < n_pairs; ++pair) {
      threshold_matrix(patch, pair) = thresholds[static_cast<std::size_t>(patch) * n_pairs + pair];
    }
  }
  Rcpp::LogicalVector valid_out(static_cast<R_xlen_t>(n_cells));
  for (std::size_t cell = 0; cell < n_cells; ++cell) {
    valid_out[static_cast<R_xlen_t>(cell)] = valid[cell] != 0;
  }
  return Rcpp::List::create(
      Rcpp::Named("valid") = valid_out,
      Rcpp::Named("thresholds") = threshold_matrix,
      Rcpp::Named("masks") = masks,
      Rcpp::Named("mask_bytes") = bytes);
}

// [[Rcpp::export]]
Rcpp::NumericVector ubestarfm_predict_estarfm_cpp(
    const Rcpp::NumericVector& references,
    const Rcpp::RawVector& masks,
    const Rcpp::NumericVector& targets,
    int nrow,
    int ncol,
    int n_targets,
    int window_radius,
    bool bias_correction,
    bool regression,
    double min_coarse_change,
    int similarity_rule,
    double value_min,
    double value_max,
    int workers) {
  const std::size_t n_cells = cell_count(nrow, ncol);
  const std::vector<const double*> images = image_pointers(references, 4, n_cells);
  if (static_cast<std::size_t>(targets.size()) != n_cells * static_cast<std::size_t>(n_targets)) {
    Rcpp::stop("The targets do not match the given dimensions.");
  }
  if (static_cast<std::size_t>(masks.size()) !=
      n_cells * static_cast<std::size_t>(ubestarfm::mask_bytes(window_radius))) {
    Rcpp::stop("The similar pixels of the model do not match its images and window.");
  }
  std::vector<unsigned char> valid(n_cells);
  ubestarfm::joint_validity(images.data(), 4, n_cells, valid.data());

  ubestarfm::EstarfmOptions options;
  options.window_radius = window_radius;
  options.bias_correction = bias_correction;
  options.regression = regression;
  options.min_coarse_change = min_coarse_change;
  options.similarity_rule = similarity_rule;
  options.value_min = value_min;
  options.value_max = value_max;

  Rcpp::NumericVector out(static_cast<R_xlen_t>(n_cells) * n_targets);
  ubestarfm::estarfm_predict(
      images[0], images[1], images[2], images[3], valid.data(), RAW(masks), nrow, ncol,
      targets.begin(), n_targets, options, out.begin(), workers);
  return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector ubestarfm_predict_starfm_cpp(
    const Rcpp::NumericVector& references,
    int n_images,
    const Rcpp::NumericMatrix& thresholds,
    int patch_size,
    const Rcpp::NumericVector& targets,
    int nrow,
    int ncol,
    int n_targets,
    int window_radius,
    bool strict,
    bool temporal_weight,
    double fine_uncertainty,
    double coarse_uncertainty,
    double scale,
    int workers) {
  if (n_images != 2 && n_images != 4) {
    Rcpp::stop("The references must hold one or two pairs of images.");
  }
  const int n_pairs = n_images / 2;
  const std::size_t n_cells = cell_count(nrow, ncol);
  const std::vector<const double*> images = image_pointers(references, n_images, n_cells);
  if (static_cast<std::size_t>(targets.size()) != n_cells * static_cast<std::size_t>(n_targets)) {
    Rcpp::stop("The targets do not match the given dimensions.");
  }
  const int n_patches = ubestarfm::patch_count(nrow, patch_size) *
                        ubestarfm::patch_count(ncol, patch_size);
  if (thresholds.nrow() != n_patches || thresholds.ncol() != n_pairs) {
    Rcpp::stop("The thresholds of the model do not match its patches and pairs.");
  }
  // The kernel reads the thresholds patch by patch.
  std::vector<double> threshold_rows(static_cast<std::size_t>(n_patches) * n_pairs);
  for (int patch = 0; patch < n_patches; ++patch) {
    for (int pair = 0; pair < n_pairs; ++pair) {
      threshold_rows[static_cast<std::size_t>(patch) * n_pairs + pair] = thresholds(patch, pair);
    }
  }
  std::vector<unsigned char> valid(n_cells);
  ubestarfm::joint_validity(images.data(), n_images, n_cells, valid.data());

  const std::vector<const double*> fine(images.begin(), images.begin() + n_pairs);
  const std::vector<const double*> coarse(images.begin() + n_pairs, images.end());

  ubestarfm::StarfmOptions options;
  options.window_radius = window_radius;
  options.strict = strict;
  options.temporal_weight = temporal_weight;
  options.fine_uncertainty = fine_uncertainty;
  options.coarse_uncertainty = coarse_uncertainty;
  options.scale = scale;

  Rcpp::NumericVector out(static_cast<R_xlen_t>(n_cells) * n_targets);
  ubestarfm::starfm_predict(
      fine.data(), coarse.data(), n_pairs, valid.data(), threshold_rows.data(), patch_size,
      nrow, ncol, targets.begin(), n_targets, options, out.begin(), workers);
  return out;
}

// values: n_time images, one after another.
// [[Rcpp::export]]
Rcpp::NumericVector ubestarfm_fill_linear_cpp(
    const Rcpp::NumericVector& values,
    const Rcpp::NumericVector& times,
    double limit,
    bool one_sided,
    int workers) {
  const int n_time = static_cast<int>(times.size());
  if (n_time < 1 || values.size() % n_time != 0) {
    Rcpp::stop("The values do not match the number of dates.");
  }
  const std::size_t n_cells = static_cast<std::size_t>(values.size() / n_time);
  Rcpp::NumericVector out(values.size());
  ubestarfm::fill_linear(
      values.begin(), n_time, n_cells, times.begin(), limit, one_sided, out.begin(), workers);
  return out;
}

// [[Rcpp::export]]
Rcpp::NumericVector ubestarfm_fill_savgol_cpp(
    const Rcpp::NumericVector& values,
    const Rcpp::IntegerVector& slots,
    int window_length,
    int polyorder,
    double limit,
    bool one_sided,
    bool replace_all,
    int workers) {
  const int n_time = static_cast<int>(slots.size());
  if (n_time < 1 || values.size() % n_time != 0) {
    Rcpp::stop("The values do not match the number of dates.");
  }
  const std::size_t n_cells = static_cast<std::size_t>(values.size() / n_time);
  Rcpp::NumericVector out(values.size());
  ubestarfm::fill_savgol(
      values.begin(), n_time, n_cells, slots.begin(), window_length, polyorder, limit, one_sided,
      replace_all, out.begin(), workers);
  return out;
}

// [[Rcpp::export]]
std::string ubestarfm_kernel_version_cpp() {
  return ubestarfm::kKernelVersion;
}

// R finds the routines of this file through their registered symbols only
// and never by name. The checks of the development version of R for CRAN ask
// this of a package (Writing R Extensions, section Registering native
// routines). Rcpp calls the function when R loads the package.
// [[Rcpp::init]]
void ubestarfm_force_symbols(DllInfo* dll) {
  R_forceSymbols(dll, TRUE);
}
