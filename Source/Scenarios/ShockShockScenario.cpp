#include "ShockShockScenario.hpp"

//height
constexpr RealType h = 10;

//base momentum
constexpr RealType hu = 5 * h;

Scenarios::ShockShockScenario::ShockShockScenario(unsigned int size):
  size_(size) {}

RealType Scenarios::ShockShockScenario::getCellSize() const { return RealType(1000) / size_; }

RealType Scenarios::ShockShockScenario::getHeight(unsigned int pos) const {
  return h;
}

RealType Scenarios::ShockShockScenario::getMomentum(unsigned int pos) const {
  if (pos <= size_ / 2) {
    return hu;
  }

  return - hu;
}

RealType Scenarios::ShockShockScenario::getBathymetry(unsigned int pos) const {
  return RealType{0};
}
