// File: _core.cpp
// Objective: Bind the C++ kernel (cpp/include/ubestarfm) to Python.
// Author: Yi Yu (with assistance from Claude)
// Created: 2026-12-27
// Last updated: 2026-12-27
// Notes: Compiled by setup.py into the module `ubestarfm._core`. The
//   functions take C-contiguous float64 arrays, release the interpreter lock
//   while the kernel runs, and are called by `ubestarfm.api` and
//   `ubestarfm.gapfill`, which check the arguments.

#include <cstddef>
#include <stdexcept>
#include <vector>

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include "ubestarfm/ubestarfm.hpp"

namespace py = pybind11;

namespace {

using DoubleArray = py::array_t<double, py::array::c_style | py::array::forcecast>;
using ByteArray = py::array_t<unsigned char, py::array::c_style | py::array::forcecast>;
using IntArray = py::array_t<int, py::array::c_style | py::array::forcecast>;

void require(bool condition, const char* message) {
  if (!condition) {
    throw std::invalid_argument(message);
  }
}

// Thresholds, validity and (for ESTARFM and ubESTARFM) the similar pixels.
//   references: (4, rows, cols) as fine_1, fine_2, coarse_1, coarse_2, or
//   (2, rows, cols) as fine_1, coarse_1.
py::dict train(
    DoubleArray references,
    int window_radius,
    int patch_size,
    double n_classes,
    bool sample_sd,
    bool make_masks,
    int workers) {
  require(references.ndim() == 3, "references must have three dimensions.");
  const int n_images = static_cast<int>(references.shape(0));
  require(n_images == 2 || n_images == 4, "references must hold one or two pairs.");
  require(window_radius >= 1 && patch_size >= 1, "window_radius and patch_size must be positive.");
  const int n_pairs = n_images / 2;
  const int nrow = static_cast<int>(references.shape(1));
  const int ncol = static_cast<int>(references.shape(2));
  const std::size_t n_cells = static_cast<std::size_t>(nrow) * ncol;
  const double* data = references.data();

  std::vector<const double*> images(static_cast<std::size_t>(n_images));
  for (int i = 0; i < n_images; ++i) {
    images[i] = data + n_cells * static_cast<std::size_t>(i);
  }
  // The fine images come first.
  std::vector<const double*> fine(images.begin(), images.begin() + n_pairs);

  const int n_patches = ubestarfm::patch_count(nrow, patch_size) *
                        ubestarfm::patch_count(ncol, patch_size);
  py::array_t<unsigned char> valid({nrow, ncol});
  py::array_t<double> thresholds({n_patches, n_pairs});
  const int bytes = ubestarfm::mask_bytes(window_radius);
  py::array_t<unsigned char> masks(
      make_masks ? std::vector<py::ssize_t>{static_cast<py::ssize_t>(n_cells), bytes}
                 : std::vector<py::ssize_t>{0, bytes});
  unsigned char* valid_data = valid.mutable_data();
  double* threshold_data = thresholds.mutable_data();
  unsigned char* mask_data = masks.mutable_data();

  {
    py::gil_scoped_release release;
    ubestarfm::joint_validity(images.data(), n_images, n_cells, valid_data);
    ubestarfm::similarity_thresholds(
        fine.data(), n_pairs, nrow, ncol, patch_size, n_classes, sample_sd, threshold_data);
    if (make_masks) {
      require(n_pairs == 2, "The similar-pixel masks need two pairs.");
      ubestarfm::similar_pixel_masks(
          images[0], images[1], valid_data, nrow, ncol, window_radius, patch_size,
          threshold_data, mask_data, workers);
    }
  }

  py::dict result;
  result["valid"] = valid;
  result["thresholds"] = thresholds;
  result["masks"] = masks;
  return result;
}

py::array_t<double> predict_estarfm(
    DoubleArray references,
    ByteArray valid,
    ByteArray masks,
    DoubleArray targets,
    int window_radius,
    bool bias_correction,
    bool regression,
    double min_coarse_change,
    int similarity_rule,
    double value_min,
    double value_max,
    int workers) {
  require(references.ndim() == 3 && references.shape(0) == 4,
          "references must have the shape (4, rows, cols).");
  require(targets.ndim() == 3, "targets must have three dimensions.");
  const int nrow = static_cast<int>(references.shape(1));
  const int ncol = static_cast<int>(references.shape(2));
  const std::size_t n_cells = static_cast<std::size_t>(nrow) * ncol;
  require(targets.shape(1) == nrow && targets.shape(2) == ncol,
          "targets must match the shape of the references.");
  require(static_cast<std::size_t>(valid.size()) == n_cells, "valid must match the references.");
  require(static_cast<std::size_t>(masks.size()) ==
              n_cells * static_cast<std::size_t>(ubestarfm::mask_bytes(window_radius)),
          "masks do not match the references and the window.");
  const int n_targets = static_cast<int>(targets.shape(0));

  ubestarfm::EstarfmOptions options;
  options.window_radius = window_radius;
  options.bias_correction = bias_correction;
  options.regression = regression;
  options.min_coarse_change = min_coarse_change;
  options.similarity_rule = similarity_rule;
  options.value_min = value_min;
  options.value_max = value_max;

  py::array_t<double> out({n_targets, nrow, ncol});
  const double* data = references.data();
  const unsigned char* valid_data = valid.data();
  const unsigned char* mask_data = masks.data();
  const double* target_data = targets.data();
  double* out_data = out.mutable_data();
  {
    py::gil_scoped_release release;
    ubestarfm::estarfm_predict(
        data, data + n_cells, data + 2 * n_cells, data + 3 * n_cells, valid_data, mask_data,
        nrow, ncol, target_data, n_targets, options, out_data, workers);
  }
  return out;
}

py::array_t<double> predict_starfm(
    DoubleArray references,
    ByteArray valid,
    DoubleArray thresholds,
    int patch_size,
    DoubleArray targets,
    int window_radius,
    bool strict,
    bool temporal_weight,
    double fine_uncertainty,
    double coarse_uncertainty,
    double scale,
    int workers) {
  require(references.ndim() == 3, "references must have three dimensions.");
  const int n_images = static_cast<int>(references.shape(0));
  require(n_images == 2 || n_images == 4, "references must hold one or two pairs.");
  const int n_pairs = n_images / 2;
  const int nrow = static_cast<int>(references.shape(1));
  const int ncol = static_cast<int>(references.shape(2));
  const std::size_t n_cells = static_cast<std::size_t>(nrow) * ncol;
  require(targets.ndim() == 3 && targets.shape(1) == nrow && targets.shape(2) == ncol,
          "targets must match the shape of the references.");
  require(static_cast<std::size_t>(valid.size()) == n_cells, "valid must match the references.");
  const int n_patches = ubestarfm::patch_count(nrow, patch_size) *
                        ubestarfm::patch_count(ncol, patch_size);
  require(thresholds.size() == static_cast<py::ssize_t>(n_patches) * n_pairs,
          "thresholds do not match the patches and the pairs.");
  const int n_targets = static_cast<int>(targets.shape(0));

  ubestarfm::StarfmOptions options;
  options.window_radius = window_radius;
  options.strict = strict;
  options.temporal_weight = temporal_weight;
  options.fine_uncertainty = fine_uncertainty;
  options.coarse_uncertainty = coarse_uncertainty;
  options.scale = scale;

  // The images of a model are stored as fine_1, fine_2, coarse_1, coarse_2
  // (two pairs) or as fine_1, coarse_1 (one pair).
  const double* data = references.data();
  std::vector<const double*> fine(static_cast<std::size_t>(n_pairs));
  std::vector<const double*> coarse(static_cast<std::size_t>(n_pairs));
  for (int pair = 0; pair < n_pairs; ++pair) {
    fine[pair] = data + n_cells * static_cast<std::size_t>(pair);
    coarse[pair] = data + n_cells * static_cast<std::size_t>(n_pairs + pair);
  }

  py::array_t<double> out({n_targets, nrow, ncol});
  const unsigned char* valid_data = valid.data();
  const double* threshold_data = thresholds.data();
  const double* target_data = targets.data();
  double* out_data = out.mutable_data();
  {
    py::gil_scoped_release release;
    ubestarfm::starfm_predict(
        fine.data(), coarse.data(), n_pairs, valid_data, threshold_data, patch_size, nrow, ncol,
        target_data, n_targets, options, out_data, workers);
  }
  return out;
}

// values: (time, cells).
py::array_t<double> fill_linear(
    DoubleArray values, DoubleArray times, double limit, bool one_sided, int workers) {
  require(values.ndim() == 2, "values must have the shape (time, cells).");
  const int n_time = static_cast<int>(values.shape(0));
  const std::size_t n_cells = static_cast<std::size_t>(values.shape(1));
  require(times.size() == n_time, "times must have one value per image.");
  py::array_t<double> out({static_cast<py::ssize_t>(n_time), static_cast<py::ssize_t>(n_cells)});
  const double* value_data = values.data();
  const double* time_data = times.data();
  double* out_data = out.mutable_data();
  {
    py::gil_scoped_release release;
    ubestarfm::fill_linear(
        value_data, n_time, n_cells, time_data, limit, one_sided, out_data, workers);
  }
  return out;
}

py::array_t<double> fill_savgol(
    DoubleArray values,
    IntArray slots,
    int window_length,
    int polyorder,
    double limit,
    bool one_sided,
    bool replace_all,
    int workers) {
  require(values.ndim() == 2, "values must have the shape (time, cells).");
  const int n_time = static_cast<int>(values.shape(0));
  const std::size_t n_cells = static_cast<std::size_t>(values.shape(1));
  require(slots.size() == n_time && n_time >= 1, "slots must have one value per image.");
  py::array_t<double> out({static_cast<py::ssize_t>(n_time), static_cast<py::ssize_t>(n_cells)});
  const double* value_data = values.data();
  const int* slot_data = slots.data();
  double* out_data = out.mutable_data();
  {
    py::gil_scoped_release release;
    ubestarfm::fill_savgol(
        value_data, n_time, n_cells, slot_data, window_length, polyorder, limit, one_sided,
        replace_all, out_data, workers);
  }
  return out;
}

py::array_t<double> savgol_coefficients(int window_length, int polyorder) {
  const std::vector<double> coefficients =
      ubestarfm::savgol_coefficients(window_length, polyorder);
  py::array_t<double> out({window_length, window_length});
  std::copy(coefficients.begin(), coefficients.end(), out.mutable_data());
  return out;
}

}  // namespace

PYBIND11_MODULE(_core, module) {
  module.doc() = "C++ kernel of ubestarfm (see cpp/include/ubestarfm).";
  module.attr("kernel_version") = ubestarfm::kKernelVersion;
  module.def("train", &train);
  module.def("predict_estarfm", &predict_estarfm);
  module.def("predict_starfm", &predict_starfm);
  module.def("fill_linear", &fill_linear);
  module.def("fill_savgol", &fill_savgol);
  module.def("savgol_coefficients", &savgol_coefficients);
  module.def("f_upper_tail", &ubestarfm::f_upper_tail);
  module.def("mask_bytes", &ubestarfm::mask_bytes);
}
