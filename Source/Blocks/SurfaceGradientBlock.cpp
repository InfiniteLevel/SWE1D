/**
 * @file
 *  This file is part of SWE1D
 *
 *  SWE1D is free software: you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation, either version 3 of the License, or
 *  (at your option) any later version.
 *
 *  SWE1D is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with SWE1D.  If not, see <http://www.gnu.org/licenses/>.
 *
 *  Diese Datei ist Teil von SWE1D.
 *
 *  SWE1D ist Freie Software: Sie koennen es unter den Bedingungen
 *  der GNU General Public License, wie von der Free Software Foundation,
 *  Version 3 der Lizenz oder (nach Ihrer Option) jeder spaeteren
 *  veroeffentlichten Version, weiterverbreiten und/oder modifizieren.
 *
 *  SWE1D wird in der Hoffnung, dass es nuetzlich sein wird, aber
 *  OHNE JEDE GEWAEHELEISTUNG, bereitgestellt; sogar ohne die implizite
 *  Gewaehrleistung der MARKTFAEHIGKEIT oder EIGNUNG FUER EINEN BESTIMMTEN
 *  ZWECK. Siehe die GNU General Public License fuer weitere Details.
 *
 *  Sie sollten eine Kopie der GNU General Public License zusammen mit diesem
 *  Programm erhalten haben. Wenn nicht, siehe <http://www.gnu.org/licenses/>.
 *
 * @copyright 2013 Technische Universitaet Muenchen
 * @author Sebastian Rettenberger <rettenbs@in.tum.de>
 */

#include "SurfaceGradientBlock.hpp"
#include <stdexcept>

Blocks::SurfaceGradientBlock::SurfaceGradientBlock(RealType* h, RealType* hu, RealType* b, unsigned int size, RealType cellSize):
  h_(h),
  hu_(hu),
  b_(b),
  size_(size),
  cellSize_(cellSize){

  // Allocate net updates
  hNetUpdatesLeft_   = new RealType[size + 1];
  hNetUpdatesRight_  = new RealType[size + 1];
  huNetUpdatesLeft_  = new RealType[size + 1];
  huNetUpdatesRight_ = new RealType[size + 1];
  zB_ = new RealType[size + 2];

  RealType lowestBath = std::numeric_limits<RealType>::max();
  for(size_t i = 0; i < size_ + 2; ++i){
    lowestBath = std::fmin(lowestBath, b_[i]);
  }
  for (size_t i = 0; i < size_ + 2; ++i) {
      zB_[i] = -lowestBath + b_[i];
  }
}

/**
 * If no bathymetry is specified, the SurfaceGradientBlock uses 0 as a standard value for it.
 */
Blocks::SurfaceGradientBlock::SurfaceGradientBlock(RealType* h, RealType* hu, unsigned int size, RealType cellSize):
  h_(h),
  hu_(hu),
  size_(size),
  cellSize_(cellSize){
  b_ = new RealType [size+2]{0.0};

  // Allocate net updates
  hNetUpdatesLeft_   = new RealType[size + 1];
  hNetUpdatesRight_  = new RealType[size + 1];
  huNetUpdatesLeft_  = new RealType[size + 1];
  huNetUpdatesRight_ = new RealType[size + 1];
  zB_ = new RealType[size + 2]{0.0};
}

Blocks::SurfaceGradientBlock::~SurfaceGradientBlock() {
  // Free allocated memory
  delete[] hNetUpdatesLeft_;
  delete[] hNetUpdatesRight_;
  delete[] huNetUpdatesLeft_;
  delete[] huNetUpdatesRight_;
  delete[] zB_;
}

RealType Blocks::SurfaceGradientBlock::minmodLimiter(RealType a, RealType b){
  return fmax(0, fmin(a,b));
}

RealType Blocks::SurfaceGradientBlock::vanLeerLimiter(RealType a, RealType b){
  if(a ==0 && b == 0){
    return 0;
  }
  return (a*fabs(b) + fabs(a)*b)/(fabs(a) + fabs(b));
}

RealType Blocks::SurfaceGradientBlock::avgLimiter(RealType a, RealType b){
  return (a + b) / 2;
}

RealType Blocks::SurfaceGradientBlock::superbeeLimiter(RealType a, RealType b) {
  RealType s = b >= 0 ? 1 : -1;
  return s * fmax(fmax(0, fmin(2 * fabs(b), s * a)), fmin(fabs(b), 2 * s * a));
}

RealType Blocks::SurfaceGradientBlock::computeGradient(RealType left, RealType middle, RealType right, RealType distance, std::function<RealType(RealType, RealType)> limiter = Blocks::SurfaceGradientBlock::vanLeerLimiter){
  return limiter(((right - middle) / distance), ((middle - left) / distance));
}

RealType Blocks::SurfaceGradientBlock::computeNumericalFluxes() {
  constexpr RealType g{9.81};
  constexpr RealType courantNumber{0.7}; // has to be between 0 and 1
  RealType  timestepDivisor = 0;
  for (unsigned int i = 1; i < size_ + 2; i++) {
    if (h_[i] > 0) {
      timestepDivisor = std::fmax(timestepDivisor, hu_[i]/h_[i] + sqrt(g * h_[i]));
    }
  }
  if (timestepDivisor == 0) {
    throw std::domain_error("No water heights over 0 defined anywhere. No computations are possible!");
  }
  RealType timeStep = courantNumber * cellSize_ / timestepDivisor;

  //Recalculate stillWaterLevel for each iteration. The total water height H will be the water height if all the water
  // was still (h) + deviation from that still water level (eta)
  RealType stillWaterLevel = 0;

  for(size_t i = 1; i < size_ + 1; ++i){
    stillWaterLevel += zB_[i] + h_[i];
  }
  stillWaterLevel /= size_;


  // Loop over all edges
  for (unsigned int i = 1; i < size_ + 2; i++) {

    //calculate h using sgm
      RealType leftGradient, rightGradient;
      RealType eta_i = zB_[i] + h_[i] - stillWaterLevel;

      RealType eta_im1 = zB_[i - 1] + h_[i-1] - stillWaterLevel; // naming convention: eta_im1 is eta_(i-1), etaip1 is eta_(i+1) etc.
      if(i == 1){
        //TODO: check this
        leftGradient = (eta_i - eta_im1) / cellSize_;
      }else{
        RealType eta_im2 = zB_[i - 2] + h_[i - 2] - stillWaterLevel;
        leftGradient = computeGradient(eta_im2, eta_im1, eta_i, cellSize_);
      }

      if(i == size_ + 1){
        rightGradient = (eta_i - eta_im1) / cellSize_;
      }else{
        RealType eta_ip1 = zB_[i + 1] + h_[i + 1] - stillWaterLevel;
        rightGradient = computeGradient(eta_im1, eta_i, eta_ip1, cellSize_);
      }
      //check indices from hereon
      RealType etaLeftEdge = eta_im1 + RealType(0.5) * cellSize_ * leftGradient;
      RealType etaRightEdge = eta_i - RealType(0.5) * cellSize_ * rightGradient;
      //DONE?: need to define the height and bathymetry next to the ghost cells, so that the gradient of eta can be calculated within the ghost layers, it might be possible to define the gradient there as constant, such that there is no slope in the ghost cells, since outward from there, no cells exist
    
    RealType ul = (h_[i-1] == 0) ? 0 : hu_[i-1]/h_[i-1];
    RealType ur = (h_[i] == 0) ? 0 : hu_[i] / h_[i];

    RealType h0 = stillWaterLevel - 0.5 * (zB_[i] + zB_[i-1]);

    std::cout << "Interface " << i << ": ";
    // Compute net updates
    Solvers::ExactSolver<RealType>::VecUpdate update = solver_.computeNetUpdates(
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
  }
  return timeStep;
}

void Blocks::SurfaceGradientBlock::updateUnknowns(RealType dt) {
  // Loop over all inner cells
  for (unsigned int i = 1; i < size_ + 1; i++) {
      if (h_[i] != 0) {
        h_[i] -= (hNetUpdatesRight_[i - 1] + hNetUpdatesLeft_[i]);
        hu_[i] -= (huNetUpdatesRight_[i - 1] + huNetUpdatesLeft_[i]);
      }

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

  b_[0]          = b_[1];
  b_[size_ + 1]  = b_[size_];
}

void Blocks::SurfaceGradientBlock::setRightReflectiveBoundaryConditions() {
  h_[0]         = h_[1];
  h_[size_ + 1] = 0;

  hu_[0]         = hu_[1];
  hu_[size_ + 1] = hu_[size_];

  b_[0]          = b_[1];
  b_[size_ + 1]  = b_[size_];
}
