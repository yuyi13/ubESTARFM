// File: common.hpp
// Objective: Shared helpers of the ubESTARFM kernel: patches, thresholds,
//   validity and a thread pool.
// Author: Yi Yu (with assistance from Claude)
// Created: 2026-12-27
// Last updated: 2026-12-27
// Notes: Header-only C++17 with the standard library alone. Every image is a
//   row-major array of doubles with nrow * ncol values; a missing value is
//   any value that is not finite. The Python package and the R package
//   compile these headers, so both give the same numbers.

#ifndef UBESTARFM_COMMON_HPP
#define UBESTARFM_COMMON_HPP

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <exception>
#include <limits>
#include <mutex>
#include <thread>
#include <vector>

namespace ubestarfm {

constexpr const char* kKernelVersion = "3.0.0";

inline double missing_value() {
  return std::numeric_limits<double>::quiet_NaN();
}

// Number of patches along one axis of length n. Written without the sum
// n + patch_size, which overflows for a patch size close to the largest int.
inline int patch_count(int n, int patch_size) {
  return n <= 0 ? 0 : (n - 1) / patch_size + 1;
}

// Patches are counted row by row, as in the published code.
inline int patch_index(int row, int col, int patch_size, int patches_per_row) {
  return (row / patch_size) * patches_per_row + col / patch_size;
}

// Run task(i) for every i in [0, count) on up to `workers` threads. Each task
// writes to its own part of the output, so the result does not depend on the
// number of threads.
template <class Task>
void parallel_for(std::size_t count, int workers, Task task) {
  const std::size_t threads =
      std::min<std::size_t>(static_cast<std::size_t>(std::max(workers, 1)), count);
  if (threads <= 1) {
    for (std::size_t i = 0; i < count; ++i) {
      task(i);
    }
    return;
  }

  std::atomic<std::size_t> next{0};
  std::exception_ptr error;
  std::mutex error_mutex;
  auto run = [&]() {
    try {
      for (;;) {
        const std::size_t i = next.fetch_add(1);
        if (i >= count) {
          break;
        }
        task(i);
      }
    } catch (...) {
      std::lock_guard<std::mutex> lock(error_mutex);
      if (!error) {
        error = std::current_exception();
      }
      next.store(count);
    }
  };

  std::vector<std::thread> pool;
  pool.reserve(threads - 1);
  try {
    for (std::size_t t = 1; t < threads; ++t) {
      pool.emplace_back(run);
    }
  } catch (...) {
    // The system gave no further thread. The threads that started and this
    // one share the tasks, so the work is still completed.
  }
  run();
  for (std::thread& thread : pool) {
    thread.join();
  }
  if (error) {
    std::rethrow_exception(error);
  }
}

// valid[cell] is 1 where every one of the images is finite.
inline void joint_validity(
    const double* const* images,
    int n_images,
    std::size_t n_cells,
    unsigned char* valid) {
  for (std::size_t cell = 0; cell < n_cells; ++cell) {
    unsigned char ok = 1;
    for (int image = 0; image < n_images; ++image) {
      if (!std::isfinite(images[image][cell])) {
        ok = 0;
        break;
      }
    }
    valid[cell] = ok;
  }
}

// Standard deviation of the finite values of one image inside a patch.
// `sample` divides by n - 1 (IDL and R), otherwise by n (OpenCV). Fewer than
// two finite values give a missing value, and no pixel is then similar.
inline double patch_sd(
    const double* image,
    int ncol,
    int row_start,
    int row_end,
    int col_start,
    int col_end,
    bool sample) {
  long long count = 0;
  double sum = 0.0;
  for (int row = row_start; row < row_end; ++row) {
    const double* line = image + static_cast<std::size_t>(row) * ncol;
    for (int col = col_start; col < col_end; ++col) {
      if (std::isfinite(line[col])) {
        sum += line[col];
        ++count;
      }
    }
  }
  if (count < 2) {
    return missing_value();
  }

  // A second pass corrects the rounding of the first mean, as R does.
  double mean = sum / static_cast<double>(count);
  double residual = 0.0;
  for (int row = row_start; row < row_end; ++row) {
    const double* line = image + static_cast<std::size_t>(row) * ncol;
    for (int col = col_start; col < col_end; ++col) {
      if (std::isfinite(line[col])) {
        residual += line[col] - mean;
      }
    }
  }
  mean += residual / static_cast<double>(count);

  double squares = 0.0;
  for (int row = row_start; row < row_end; ++row) {
    const double* line = image + static_cast<std::size_t>(row) * ncol;
    for (int col = col_start; col < col_end; ++col) {
      if (std::isfinite(line[col])) {
        const double deviation = line[col] - mean;
        squares += deviation * deviation;
      }
    }
  }
  const double divisor = static_cast<double>(sample ? count - 1 : count);
  return std::sqrt(squares / divisor);
}

// Threshold of similarity for every patch and every fine image:
//   thresholds[patch * n_images + image] = 2 * sd / n_classes.
// A pixel is similar to the central pixel when their fine values differ by
// less than the threshold of the patch that holds the central pixel.
inline void similarity_thresholds(
    const double* const* fine,
    int n_images,
    int nrow,
    int ncol,
    int patch_size,
    double n_classes,
    bool sample,
    double* thresholds) {
  const int patches_per_col = patch_count(nrow, patch_size);
  const int patches_per_row = patch_count(ncol, patch_size);
  for (int patch_row = 0; patch_row < patches_per_col; ++patch_row) {
    for (int patch_col = 0; patch_col < patches_per_row; ++patch_col) {
      const int row_start = patch_row * patch_size;
      const int col_start = patch_col * patch_size;
      const int row_end = row_start + std::min(patch_size, nrow - row_start);
      const int col_end = col_start + std::min(patch_size, ncol - col_start);
      const int patch = patch_row * patches_per_row + patch_col;
      for (int image = 0; image < n_images; ++image) {
        const double sd = patch_sd(
            fine[image], ncol, row_start, row_end, col_start, col_end, sample);
        thresholds[static_cast<std::size_t>(patch) * n_images + image] =
            sd * 2.0 / n_classes;
      }
    }
  }
}

}  // namespace ubestarfm

#endif  // UBESTARFM_COMMON_HPP
