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

#pragma once

#if defined(ENABLE_EXACT_SGM_SOLVER)
#include "Solvers/ExactSolver.hpp"
#elif defined(ENABLE_FWAVE_SGM_SOLVER)
#include "Solvers/FWaveSolver.hpp"
#endif

#include <functional>

#include "Tools/RealType.hpp"

namespace Blocks {

  /**
   * Allocated variables:
   *   unknowns h,hu are defined on grid indices [0,..,n+1] (done by the caller)
   *     -> computational domain is [1,..,nx]
   *     -> plus ghost cell layer
   *
   *   net-updates are defined for edges with indices [0,..,n]
   *
   * A left/right net update with index (i-1) is located on the edge between
   *   cells with index (i-1) and (i):
   * <pre>
   *   *********************
   *   *         *         *
   *   *  (i-1)  *   (i)   *
   *   *         *         *
   *   *********************
   *
   *             *
   *            ***
   *           *****
   *             *
   *             *
   *    NetUpdatesLeft(i-1)
   *             or
   *    NetUpdatesRight(i-1)
   * </pre>
   */
  class SurfaceGradientBlock {
  private:
    RealType* h_;
    RealType* hu_;
    RealType* b_;
    RealType* zB_;

    RealType* hNetUpdatesLeft_;
    RealType* hNetUpdatesRight_;

    RealType* huNetUpdatesLeft_;
    RealType* huNetUpdatesRight_;

    unsigned int size_;

    RealType cellSize_;
    RealType stillWaterLevel_;

/** The solver used in computeNumericalFluxes */
#if defined(ENABLE_EXACT_SGM_SOLVER)
    Solvers::ExactSolver<RealType> solver_;
#elif defined(ENABLE_FWAVE_SGM_SOLVER)
    Solvers::FWaveSolver<RealType> solver_;
#endif

  public:
    /**
     * @param h initial height array of size
     * @param hu initial momentum array of size
     * @param b initial bathymetry array of size
     * @param size Domain size (= number of cells) without ghost cells
     * @param cellSize Size of one cell
     */
    SurfaceGradientBlock(RealType* h, RealType* hu, RealType* b, unsigned int size, RealType cellSize);

    /**
     * @param h initial height array of size
     * @param hu initial momentum array of size
     * @param size Domain size (= number of cells) without ghost cells
     * @param cellSize Size of one cell
     */
    SurfaceGradientBlock(RealType* h, RealType* hu, unsigned int size, RealType cellSize);

    ~SurfaceGradientBlock();

    /**
     * Limiter for gradients, used to eliminate oscillations. Variant: minmod
     * @param a left gradient
     * @param b right gradient
     * @return The limited surface gradient
     */
    static RealType minmodLimiter(RealType a, RealType b);

    /**
     * Limiter for gradients, used to eliminate oscillations. Variant: vanLeer
     * @param a left gradient
     * @param b right gradient
     * @return The limited surface gradient
     */
    static RealType vanLeerLimiter(RealType a, RealType b);

    /**
     * Limiter for gradients, used to eliminate oscillations. Variant: superbee
     * @param a left gradient
     * @param b right gradient
     * @return The limited surface gradient
     */
    static RealType superbeeLimiter(RealType a, RealType b);

    /**
     * @brief Computes gradient between three equidistant values. Used to compute gradient of one cell by comparing its
     * value with the two neighboring cells.
     * @param left Value of the cell left to our main cell
     * @param middle Value of the main cell
     * @param right Value of the cell right to our main cell
     * @param distance Distance between cell centers
     * @param limiter Function that is applied to the gradient of left cell to main cell and main cell to right cell
     * @return Gradient
     */
    RealType computeGradient(
      RealType                                    left,
      RealType                                    middle,
      RealType                                    right,
      RealType                                    distance,
      std::function<RealType(RealType, RealType)> limiter
    );

    /**
     * Calculates the numerical fluxes using the surface gradient method in combination with an exact riemann solver,
     * fills the net update arrays
     * @return the timestep
     */
    RealType computeNumericalFluxes();

    /**
     * Applies the net updates calculated in computeNumericalFluxes to h and hu arrays. Call computeNumericalFluxes
     * beforehand
     * @param dt timestep (unused for the Surface-Gradient-Block updates)
     */
    void updateUnknowns(RealType dt);

    /**
     * Updates h and hu according to the outflow condition to both
     * boundaries
     */
    void setOutflowBoundaryConditions();

    /**
     * Creates Boundary Conditions where the right boundary is reflective and the left is outflowing
     */
    void setRightReflectiveBoundaryConditions();
  };

} // namespace Blocks