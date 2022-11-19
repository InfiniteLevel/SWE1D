#include "RightWaveScenario.hpp"

//height
constexpr RealType h = 10;

//base momentum
constexpr RealType hu = 5 * h;

Scenarios::RightWaveScenario::RightWaveScenario(unsigned int size):
  size_(size) {}

RealType Scenarios::RightWaveScenario::getCellSize() const { return RealType(1000) / size_; }

RealType Scenarios::RightWaveScenario::getHeight(unsigned int pos) const {
  return h;
}

RealType Scenarios::RightWaveScenario::getMomentum(unsigned int pos) const {
  return hu;
}

RealType Scenarios::RightWaveScenario::getBathymetry(unsigned int pos) const {
  return RealType{0};
}
