#include "SurfaceGradientBlock.hpp"

#include <stdexcept>

Blocks::SurfaceGradientBlock::SurfaceGradientBlock(
  RealType* h, RealType* hu, RealType* b, unsigned int size, RealType cellSize
):
  h_(h),
  hu_(hu),
  b_(b),
  size_(size),
  cellSize_(cellSize),
  stillWaterLevel_(0.) {

  // Allocate net updates
  hNetUpdatesLeft_   = new RealType[size + 1];
  hNetUpdatesRight_  = new RealType[size + 1];
  huNetUpdatesLeft_  = new RealType[size + 1];
  huNetUpdatesRight_ = new RealType[size + 1];
  zB_                = new RealType[size + 2];

  // calculate the lowest bathymetry as a base level for zB
  RealType lowestBath = std::numeric_limits<RealType>::max();
  for (size_t i = 0; i < size_ + 2; ++i) {
    lowestBath = std::fmin(lowestBath, b_[i]);
  }
  // calculate the zB values
  for (size_t i = 0; i < size_ + 2; ++i) {
    zB_[i] = -lowestBath + b_[i];
  }

  // calculate still water level
  // The total water height H will be the water height if all the water was still (h) + deviation from that still water level (eta)
  for (size_t i = 1; i < size_ + 1; ++i) {
    stillWaterLevel_ += zB_[i] + h_[i];
  }
  stillWaterLevel_ /= size_;
}

/**
 * If no bathymetry is specified, the SurfaceGradientBlock uses 0 as a standard value for it.
 */
Blocks::SurfaceGradientBlock::SurfaceGradientBlock(RealType* h, RealType* hu, unsigned int size, RealType cellSize):
  h_(h),
  hu_(hu),
  size_(size),
  cellSize_(cellSize),
  stillWaterLevel_(0.) {
  b_ = new RealType[size + 2]{0.0};

  // Allocate net updates
  hNetUpdatesLeft_   = new RealType[size + 1];
  hNetUpdatesRight_  = new RealType[size + 1];
  huNetUpdatesLeft_  = new RealType[size + 1];
  huNetUpdatesRight_ = new RealType[size + 1];
  // as the bathymetry is zero everywhere, zB is too
  zB_ = new RealType[size + 2]{0.0};

  // calculate still water level
  // The total water height H will be the water height if all the water was still (h) + deviation from that still water level (eta)
  for (size_t i = 1; i < size_ + 1; ++i) {
    stillWaterLevel_ += zB_[i] + h_[i];
  }
  stillWaterLevel_ /= size_;
}

Blocks::SurfaceGradientBlock::~SurfaceGradientBlock() {
  // Free allocated memory
  delete[] hNetUpdatesLeft_;
  delete[] hNetUpdatesRight_;
  delete[] huNetUpdatesLeft_;
  delete[] huNetUpdatesRight_;
  delete[] zB_;
}

RealType Blocks::SurfaceGradientBlock::minmodLimiter(RealType a, RealType b) { return fmax(0, fmin(a, b)); }

RealType Blocks::SurfaceGradientBlock::vanLeerLimiter(RealType a, RealType b) {
  if (a == 0 && b == 0) {
    return 0;
  }
  return (a * fabs(b) + fabs(a) * b) / (fabs(a) + fabs(b));
}

RealType Blocks::SurfaceGradientBlock::superbeeLimiter(RealType a, RealType b) {
  RealType s = b >= 0 ? 1 : -1;
  return s * fmax(fmax(0, fmin(2 * fabs(b), s * a)), fmin(fabs(b), 2 * s * a));
}

RealType Blocks::SurfaceGradientBlock::computeGradient(
  RealType                                    left,
  RealType                                    middle,
  RealType                                    right,
  RealType                                    distance,
  std::function<RealType(RealType, RealType)> limiter = Blocks::SurfaceGradientBlock::vanLeerLimiter
) {
  return limiter(((right - middle) / distance), ((middle - left) / distance));
}

RealType Blocks::SurfaceGradientBlock::computeNumericalFluxes() {
  constexpr RealType g{9.81};
  // Calculation of time step before computation of net updates
  constexpr RealType courantNumber{0.7}; // has to be between 0 and 1
  RealType           timestepDenominator = 0;
  for (unsigned int i = 1; i < size_ + 2; i++) {
    if (h_[i] > 0) {
      timestepDenominator = std::fmax(timestepDenominator, hu_[i] / h_[i] + sqrt(g * h_[i]));
    }
  }
  if (timestepDenominator == 0) {
    throw std::domain_error("No water heights over 0 defined anywhere. No computations are possible!");
  }
  RealType timeStep = courantNumber * cellSize_ / timestepDenominator;


  /**
   * Definition of variables for the Surface Gradient Method using the Exact Riemann Solver:
   * zB - bathymetry as measured from the lowest sea-ground point in the simulation domain
   * still water level - the line that the water surface would form if there was no motion in the water whatsoever
   * h - the distance at a specific point between the bathymetry and the still water level
   * eta - the deviation of the actual water height from the still water height at a specific point
   * H = h + eta; the actual total water height at a specific point; this is saved in the h_ variable to stay consistent
   * with other blocks
   */
  // Loop over all edges
  for (unsigned int i = 1; i < size_ + 2; i++) {
    RealType leftGradient, rightGradient;
    RealType eta_i = zB_[i] + h_[i] - stillWaterLevel_; // eta_i is the deviation from the still water level in cell i

    /*
     * Use the gradient between eta_(i-2), eta_(i-1) and eta_i to better estimate eta at the interface between
     * cell i-1 and cell i from the left side
     */
    RealType eta_im1 = zB_[i - 1] + h_[i - 1] - stillWaterLevel_; // naming convention: eta_im1 is eta_(i-1), eta_ip1 is
                                                                 // eta_(i+1) etc.
    // Edge case for the ghost cell region on the left side of the computation domain: Use the gradient of the i-th and
    // i-1st cell
    if (i == 1) {
      leftGradient = (eta_i - eta_im1) / cellSize_;
    } else {
      RealType eta_im2 = zB_[i - 2] + h_[i - 2] - stillWaterLevel_;
      leftGradient     = computeGradient(eta_im2, eta_im1, eta_i, cellSize_);
    }

    /*
     * Use the gradient between eta_(i-1), eta_i and eta_(i+1) to better estimate eta at the interface between
     * cell i-1 and cell i from the right side
     */
    // Edge case for the ghost cell region on the right side of the computation domain: Use the gradient of the i-th and
    // i+1st cell
    if (i == size_ + 1) {
      rightGradient = (eta_i - eta_im1) / cellSize_;
    } else {
      RealType eta_ip1 = zB_[i + 1] + h_[i + 1] - stillWaterLevel_;
      rightGradient    = computeGradient(eta_im1, eta_i, eta_ip1, cellSize_);
    }

    // Apply the gradients to eta_(i-1) and eta_i to better estimate eta at the cell interface from both sides
    RealType etaLeftEdge  = eta_im1 + RealType(0.5) * cellSize_ * leftGradient;
    RealType etaRightEdge = eta_i - RealType(0.5) * cellSize_ * rightGradient;

    // Calculate ul and ur, the velocities in the left and right cell, as they are needed as standalone values, without
    // h in the exact solver
    RealType ul = (h_[i - 1] == 0) ? 0 : hu_[i - 1] / h_[i - 1];
    RealType ur = (h_[i] == 0) ? 0 : hu_[i] / h_[i];

    RealType h0 = stillWaterLevel_ - 0.5 * (zB_[i] + zB_[i - 1]);
#ifndef NDEBUG
    std::cout << "Interface " << i << ": ";
#endif
// Compute net updates
#if defined(ENABLE_EXACT_SGM_SOLVER)
    solver_.computeNetUpdates(
      etaLeftEdge,
      etaRightEdge,
      ul,
      ur,
      h0,
      (0.5 * cellSize_) / timeStep,
      hNetUpdatesLeft_[i - 1],
      hNetUpdatesRight_[i - 1],
      huNetUpdatesLeft_[i - 1],
      huNetUpdatesRight_[i - 1]
    );
#elif defined(ENABLE_FWAVE_SGM_SOLVER)
    RealType maxEdgeSpeed = 0.0; // not used for calculation of time step in SGM
    solver_.computeNetUpdates(
      etaLeftEdge + h0,
      etaRightEdge + h0,
      (etaLeftEdge + h0) * ul,
      (etaRightEdge + h0) * ur,
      0,
      0,
      hNetUpdatesLeft_[i - 1],
      hNetUpdatesRight_[i - 1],
      huNetUpdatesLeft_[i - 1],
      huNetUpdatesRight_[i - 1],
      maxEdgeSpeed
    );
#endif
  }
  return timeStep;
}

void Blocks::SurfaceGradientBlock::updateUnknowns(RealType dt) {
  // Loop over all inner cells
  for (unsigned int i = 1; i < size_ + 1; i++) {
    if (h_[i] != 0) {
#if defined(ENABLE_EXACT_SGM_SOLVER)
      // Apply net updates by combining the left updates array at index i and right updates array at index i+1,
      // as they describe the two interfaces of one cell. Centered discretization uses both interfaces for the inner
      // cell the updates are not scaled with the timestep and cellsize, as the exact solver already factors that in
      h_[i] -= (hNetUpdatesRight_[i - 1] + hNetUpdatesLeft_[i]);
      hu_[i] -= (huNetUpdatesRight_[i - 1] + huNetUpdatesLeft_[i]);
#elif defined(ENABLE_FWAVE_SGM_SOLVER)
      h_[i] -= dt / cellSize_ * (hNetUpdatesRight_[i - 1] + hNetUpdatesLeft_[i]);
      hu_[i] -= dt / cellSize_ * (huNetUpdatesRight_[i - 1] + huNetUpdatesLeft_[i]);
#endif
    }

    // Sanity checks for non-negative heights/momenta as well as close-to-zero heights.
    if (h_[i] < 0) {
      h_[i] = hu_[i] = 0.0;
    } else if (h_[i] < 0.1) {
      hu_[i] = 0.0;
    }
  }
}

void Blocks::SurfaceGradientBlock::setOutflowBoundaryConditions() {
  h_[0]         = h_[1];
  h_[size_ + 1] = h_[size_];

  hu_[0]         = hu_[1];
  hu_[size_ + 1] = hu_[size_];

  b_[0]         = b_[1];
  b_[size_ + 1] = b_[size_];
}

void Blocks::SurfaceGradientBlock::setRightReflectiveBoundaryConditions() {
  h_[0]         = h_[1];
  h_[size_ + 1] = 0;

  hu_[0]         = hu_[1];
  hu_[size_ + 1] = hu_[size_];

  b_[0]         = b_[1];
  b_[size_ + 1] = b_[size_];
}
