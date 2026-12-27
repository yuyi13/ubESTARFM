// File: ubestarfm.hpp
// Objective: Single include of the ubESTARFM kernel.
// Author: Yi Yu (with assistance from Claude)
// Created: 2026-12-27
// Last updated: 2026-12-27
// Notes: The kernel is header-only C++17 and uses the standard library
//   alone. `ubestarfm/_core.cpp` binds it to Python and `r/src/kernel.cpp`
//   binds it to R.

#ifndef UBESTARFM_UBESTARFM_HPP
#define UBESTARFM_UBESTARFM_HPP

#include "common.hpp"
#include "estarfm.hpp"
#include "gapfill.hpp"
#include "starfm.hpp"
#include "stats.hpp"

#endif  // UBESTARFM_UBESTARFM_HPP
