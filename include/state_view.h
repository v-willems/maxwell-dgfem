#pragma once
#include "interpolation_typing.h"
#include <span>

struct StateView {
  size_t epoch;
  double time;
  std::span<Interpolation> E_interpolation;
  std::span<Interpolation> H_interpolation;
};
