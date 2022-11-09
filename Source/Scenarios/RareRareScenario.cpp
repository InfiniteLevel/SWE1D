#include "RareRareScenario.hpp"

//height
constexpr RealType h = 10;

//base momentum
constexpr RealType hu = 5 * h;

Scenarios::RareRareScenario::RareRareScenario(unsigned int size):
  size_(size) {}

RealType Scenarios::RareRareScenario::getCellSize() const { return RealType(1000) / size_; }

RealType Scenarios::RareRareScenario::getHeight(unsigned int pos) const {
  return h;
}

RealType Scenarios::RareRareScenario::getMomentum(unsigned int pos) const {
  if (pos <= size_ / 2) {
    return - hu;
  }

  return hu;
}

RealType Scenarios::RareRareScenario::getBathymetry(unsigned int pos) const {
  return RealType{0};
}