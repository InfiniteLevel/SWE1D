#pragma once
#include <cassert>
#include <cmath>
#include <iostream>
#include <vector>

#include "HelperFunctions.hpp"
#include "Matrix2x2.hpp"
#include "NewtonSolver.hpp"
#include "Vec2.hpp"

/**
 * Equation (x) or eq x refers to the x-th equation of the "Well-Balanced Finite-Volume Model for Long-Wave Runup" paper by Wei et al.
 */

namespace Solvers{
template <class RT>
class ExactSolver{
    public:
        using VecUpdate = Vec2<Vec2<RT>>;  //consists of two Vectors

        /**
         * @brief computes the update-vectors for left and right side of a riemann problem based on an exact solver with an iterative newton scheme
         * 
         * @param eta_L eta at the left side of the edge
         * @param eta_R eta at the right side of the edge
         * @param v_L velocity (u) in the left cell
         * @param v_R velocity (u) int the right cell
         * @param h_0 stillwater level - average of the left and right zB
         * @param x_t (1/2 * dx) / dt , dx=cellsize, dt=timestep
         * @param hNetUpdatesLeft reference where the computed h update to the left side will be saved
         * @param hNetUpdatesRight reference where the computed h update to the right side will be saved
         * @param huNetUpdatesLeft reference where the computed hu update to the left side will be saved
         * @param huNetUpdatesRight reference where the computed hu update to the right side will be saved
         */
        void computeNetUpdates(RT eta_L, RT eta_R, RT v_L, RT v_R, RT h_0, RT x_t, RT& hNetUpdatesLeft,
                                    RT& hNetUpdatesRight, RT& huNetUpdatesLeft, RT& huNetUpdatesRight){
            RT g{9.81};

            //eta=eta*
            //calculate the result of the equation (21) that determines eta*
            RT eta = exactSolverNewtonScheme::newton_solve(eta_L, eta_R, v_L, v_R, h_0, RT(0.000001));

            //v=u*
            //calculate u* as specified in equation (24)
            RT v = RT(0.5) * (v_L + v_R) + RT(0.5) * 
                    (exactSolverNewtonScheme::f(eta, eta_R, h_0) - exactSolverNewtonScheme::f(eta, eta_L, h_0));
            
            Vec2<RT> leftUpdate = computeUL(eta, eta_L, v_L, v, h_0, -x_t);
            Vec2<RT> rightUpdate = computeUR(eta, eta_R, v_R, v, h_0, x_t);
            hNetUpdatesLeft = leftUpdate.first / g;
            huNetUpdatesLeft = leftUpdate.second / g;
            hNetUpdatesRight = rightUpdate.first / g;
            huNetUpdatesRight = rightUpdate.second / g;
        }

    private:

    /**
     * computes the solution to the left of the discontinuity as described in equation (27) and (30)
     * 
     * @param eta eta* this is the stillwater elevation of the shear wave
     * @param eta_L eta_L
     * @param v_L u_L velocity, not a vector
     * @param v u* this is the velocity of the shear wave, not to be confused with the vector U
     * @param h_0 h0
     * @param x_t - x/t, don't forget the - , as this computes the soliution to the left (negative x region) of the discontinuity
     * @return Vec2<RT> consisting of the left solution for gh and ghu, don't forget to divide by g
     */
    Vec2<RT> computeUL(RT eta, RT eta_L, RT v_L, RT v, RT h_0, RT x_t){
        constexpr RT g{9.81};
#ifndef NDEBUG
        std::cout << "Left update: ";
#endif
        //eq 25
        Vec2<RT> shearWave = Vec2<RT> {eta + h_0, (eta + h_0)*v} * g;
        //eq 19
        Vec2<RT> u_L = Vec2<RT>{eta_L + h_0, (eta_L + h_0) * v_L} * g; 
        if(eta > eta_L){
            //eq 26, 27
            RT c_L = v_L - sqrt(g * (eta_L + h_0))* sqrt((((eta + h_0) + (eta_L + h_0)) * (eta + h_0))/(2 * std::pow(eta_L + h_0, 2)));

            if(c_L <= x_t && x_t <= v){
#ifndef NDEBUG
              std::cout << "Case 1: SHEARWAVE" << std::endl;
#endif
                return u_L - shearWave;
            }else{
#ifndef NDEBUG
                std::cout << "Case 2: UL" << std::endl;
                if(x_t > v){
                    std::cerr << "!unsupported case where x/t > v is used in computeUL\n";
                }
#endif          
                return Vec2<RT>{0, 0}; //u_L - u_L
            }
        }
        else{
            //eq 28
            RT c_HL = v_L - sqrt(g * (eta_L + h_0));
            
            //eq 29
            RT c_TL = v - sqrt(g * (eta + h_0));

            // eq 30
            if (c_TL <= x_t && x_t <= v) {
#ifndef NDEBUG
                std::cout << "Case 3: SHEARWAVE: " << shearWave.first / 9.81 << ", " << shearWave.second / 9.81 << std::endl;
#endif
                return u_L - shearWave;
            } else if (c_HL <= x_t && x_t <= c_TL) {
                //eq 31
                RT xhat_t = -fabs(x_t -v); // x_hat is supposed to be measured from the shear wave
                RT height = pow(v_L + 2 * sqrt(g * (eta_L + h_0)) - xhat_t, 2)/9.0;
                RT velocity = (v_L + 2 * sqrt(g * (eta_L + h_0)) + 2 * xhat_t) / 3.0;
                Vec2<RT> u_LFan{height,
                                height * velocity};
#ifndef NDEBUG
                std::cout << "Case 4: ULFAN: " << u_LFan.first / 9.81 << ", " << u_LFan.second / 9.81<< std::endl;
#endif
                return u_L - u_LFan;
            }else{
#ifndef NDEBUG
                std::cout << "Case 5: UL: " << u_L.first / 9.81 << ", " << u_L.second / 9.81 << std::endl;
#endif
                return Vec2<RT>{0,0}; //u_L - u_L
            }
        }
    }

    /**
     * computes the solution to the right of the discontinuity
     * 
     * @param eta eta* this is the stillwater elevation of the shear wave
     * @param eta_R eta_R
     * @param v_R u_R velocity, not a vector
     * @param v u* this is the velocity of the shear wave, not to be confused with the vector U
     * @param h_0 h0
     * @param x_t x/t
     * @return Vec2<RT> consisting of the right solution for gh and ghu, don't forget to divide by g
     */
    Vec2<RT> computeUR(RT eta, RT eta_R, RT v_R, RT v, RT h_0, RT x_t){
        constexpr RT g{9.81};
#ifndef NDEBUG
        std::cout << "Right update: ";
#endif
        //eq 25
        Vec2<RT> shearWave = Vec2<RT> {eta + h_0, (eta + h_0)*v} * g;
        //eq 20
        Vec2<RT> u_R = Vec2<RT>{eta_R + h_0, (eta_R + h_0) * v_R} * g;
        if(eta > eta_R){
            //eq 26,27
            RT c_R = v_R + sqrt(g * (eta_R + h_0))* sqrt((((eta + h_0) + (eta_R + h_0)) * (eta + h_0))/(2 * std::pow(eta_R + h_0, 2)));

            if(c_R >= x_t && x_t >= v){
#ifndef NDEBUG
                std::cout << "Case 1: SHEARWAVE: " << shearWave.first / 9.81 << ", " << shearWave.second / 9.81 << std::endl;
#endif
                return u_R - shearWave;
            }else{
#ifndef NDEBUG
                if(x_t < v){
                    std::cerr << "!unsupported case where x/t < v is used in computeUR\n";
                }
                std::cout << "Case 2: UR" << std::endl;
#endif
                return Vec2<RT>{0,0}; //u_R - u_R
            }
        }
        else{
            //eq 28
            RT c_HR = v_R + sqrt(g * (eta_R + h_0));

            //eq 29
            RT c_TR = v + sqrt(g * (eta + h_0));

            // eq 30
            if (c_TR >= x_t && x_t >= v) {
#ifndef NDEBUG
                std::cout << "Case 3: SHEARWAVE: " << shearWave.first / 9.81 << ", " << shearWave.second / 9.81 << std::endl;
#endif

                return u_R - shearWave;
            } else if (c_HR >= x_t && x_t >= c_TR) {
                RT xhat_t = fabs(x_t-v);
                //eq 31
                RT height = pow(v_R - 2 * sqrt(g * (eta_R + h_0)) + xhat_t, 2)/9.0;
                RT velocity = (v_R - 2 * sqrt(g * (eta_R + h_0)) - 2 * xhat_t) / 3.0;
                Vec2<RT> u_RFan{height,
                                height * velocity};
#ifndef NDEBUG
                std::cout << "Case 4: URFAN: " << u_RFan.first / 9.81 << ", " << u_RFan.second / 9.81 << std::endl;
#endif
                return u_R - u_RFan;
            }else{
#ifndef NDEBUG
                std::cout << "Case 5: UR: " << u_R.first / 9.81 << ", " << u_R.second / 9.81 << std::endl;
#endif
                return Vec2<RT>{0,0}; //u_R - u_R
            }
        }
    }
    
};
}