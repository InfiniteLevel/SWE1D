#include "RareRareScenario.hpp"

//height
constexpr int h = 10;

//base momentum
constexpr int hu = 5 * h;

Scenarios::RareRareScenario::RareRareScenario(unsigned int size):
  size_(size) {}

RealType Scenarios::RareRareScenario::getCellSize() const { return RealType(1000) / size_; }

unsigned int Scenarios::RareRareScenario::getHeight(unsigned int pos) const {
  return h;
}

int Scenarios::RareRareScenario::getMomentum(unsigned int pos) const {
  if (pos <= size_ / 2) {
    return - hu;
  }

  return hu;
}
