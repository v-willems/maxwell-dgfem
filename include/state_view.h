#pragma once
#include "interpolation_typing.h"
#include <span>

struct StateView {
  size_t epoch;
  double time;
  std::span<const Interpolation> E_interpolation;
  std::span<const Interpolation> H_interpolation;
};
