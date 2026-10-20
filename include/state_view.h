#include "interpolation_typing.h"
#include <span>

struct StateView {
  size_t epoch;
  double time;
  std::span<InterpolationVector> E_interpolation;
  std::span<InterpolationVector> H_interpolation;
};
