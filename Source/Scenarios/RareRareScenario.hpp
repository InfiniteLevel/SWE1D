#pragma once

#include "Tools/RealType.hpp"

namespace Scenarios {

  class RareRareScenario {
    /** Number of cells */
    const unsigned int size_;

  public:
    RareRareScenario(unsigned int size);
    ~RareRareScenario() = default;

    /**
     * @return Cell size of one cell (= domain size/number of cells)
     */
    RealType getCellSize() const;

    /**
     * @return Initial water height at pos
     */
    RealType getHeight(unsigned int pos) const;

    /**
     * @return Initial water momentum at pos
     */
    RealType getMomentum(unsigned int pos) const;

    /**
     * return Initial bathymetry at pos
     */
    RealType getBathymetry(unsigned int pos) const;
  };

} // namespace Scenarios
