#pragma once
#include <cmath>
#include <vector>
#include "HelperFunctions.hpp"
#include "Matrix2x2.hpp"
#include "Vec2.hpp"
#include <cassert>
#include <iostream>

namespace Solvers{
template <class RT>
class ExactSolver{
    public:
        using VecUpdate = Vec2<Vec2<RT>>;  //consists of two Vectors
        

        /**
         * @brief computes the update-vectors for left and right side of a riemann problem based on an exact solver with an iterative newton scheme
         * 
         * @param eta_L 
         * @param eta_R 
         * @param v_L 
         * @param v_R 
         * @param h_0 
         * @param x_t (1/2??? * dx) / dt <-- TODO : Check this velocity computation
         * @return VecUpdate 
         */
        VecUpdate computeNetUpdates(RT eta_L, RT eta_R, RT v_L, RT v_R, RT h_0, RT x_t, RT& hNetUpdatesLeft,
                                    RT& hNetUpdatesRight, RT& huNetUpdatesLeft, RT& huNetUpdatesRight){
            RT g{9.81};
            
            // TODO evaluate which accuracy is beneficial
            RT eta = exactRiemannSolve::newton_solve(eta_L, eta_R, v_L, v_R, h_0, RT(0.000001));
            // possibly have to take the sqrt of eta (See eq. 21)
            
            RT v = RT(0.5) * (v_L + v_R) + RT(0.5) * 
                    (exactRiemannSolve::f(eta, eta_R, h_0) - exactRiemannSolve::f(eta, eta_L, h_0));
            
            //Switched the hand side computation out with a mirrored left hand side computation. Afterwards changed signedness of result. (-1*(computeUL))
            Vec2<RT> leftUpdate = computeUL(eta, eta_L, v_L, v, h_0, -x_t);
            Vec2<RT> rightUpdate = computeUR(eta, eta_R, v_R, v, h_0, x_t);
            hNetUpdatesLeft = leftUpdate.first / g;
            huNetUpdatesLeft = leftUpdate.second / g;
            hNetUpdatesRight = rightUpdate.first / g;
            huNetUpdatesRight = rightUpdate.second / g;
            return VecUpdate{leftUpdate, rightUpdate};
        }

    private:
    Vec2<RT> computeUL(RT eta, RT eta_L, RT v_L, RT v, RT h_0, RT x_t){
        // DONE replace with actual value of x/t for equ. 27 and following!
        constexpr RT g{9.81};
        std::cout << "Left update: ";
        Vec2<RT> shearWave = Vec2<RT> {eta + h_0, (eta + h_0)*v} * g;
        Vec2<RT> u_L = Vec2<RT>{eta_L + h_0, (eta_L + h_0) * v_L} * g;
        if(eta > eta_L){
            //eq 26,27
            RT c_L = v_L - sqrt(g * (eta_L + h_0))* sqrt((((eta + h_0) + (eta_L + h_0)) * (eta + h_0))/(2 * std::pow(eta_L + h_0, 2)));

            if(c_L <= x_t && x_t <= v){
              std::cout << "Case 1: SHEARWAVE" << std::endl;
                return u_L - shearWave;
            }else{
                #ifndef NDEBUG
                std::cout << "Case 2: UL" << std::endl;
                if(x_t > v){
                    std::cerr << "!unsupported case where x/t > v is used in computeUL\n";
                }
                #endif
                return Vec2<RT>(0.0, 0.0);
                //also called incase x_t > v
            }
        }
        else{
            //eq 28
            RT c_HL = v_L - sqrt(g * (eta_L + h_0));
            
            //eq 29
            RT c_TL = v - sqrt(g * (eta + h_0));

            // eq 30
            if (c_TL <= x_t && x_t <= v) {
                std::cout << "Case 3: SHEARWAVE: " << shearWave.first / 9.81 << ", " << shearWave.second / 9.81 << std::endl;
                return u_L - shearWave;
            } else if (c_HL <= x_t && x_t <= c_TL) {
                //eq 31
                RT xhat_t = -fabs(x_t -v); //v davor
                RT height = pow(v_L + 2 * sqrt(g * (eta_L + h_0)) - xhat_t, 2)/9.0;
                RT firstfactorMomentum = v_L + 2 * sqrt(g * (eta_L + h_0)) + 2 * xhat_t;
                RT secondfactorMomentum = pow(v_L + 2 * sqrt(g * (eta_L + h_0)) - xhat_t, 2);
                Vec2<RT> u_LFan{height,
                                firstfactorMomentum * secondfactorMomentum / 27};

                std::cout << "Case 4: ULFAN: " << u_LFan.first / 9.81 << ", " << u_LFan.second / 9.81<< std::endl;
                return u_L - u_LFan;
            }else{
                std::cout << "Case 5: UL: " << u_L.first / 9.81 << ", " << u_L.second / 9.81 << std::endl;
                return Vec2<RT>{0,0}; //u_L - u_L
            }
        }
    }


    Vec2<RT> computeUR(RT eta, RT eta_R, RT v_R, RT v, RT h_0, RT x_t){
        // DONE replace with actual value of x/t for equ. 27 and following!
        constexpr RT g{9.81};
        std::cout << "Right update: ";
        Vec2<RT> shearWave = Vec2<RT> {eta + h_0, (eta + h_0)*v} * g;
        Vec2<RT> u_R = Vec2<RT>{eta_R + h_0, (eta_R + h_0) * v_R} * g;
        if(eta > eta_R){
            //eq 26,27
            RT c_R = v_R + sqrt(g * (eta_R + h_0))* sqrt((((eta + h_0) + (eta_R + h_0)) * (eta + h_0))/(2 * std::pow(eta_R + h_0, 2)));

            if(c_R >= x_t && x_t >= v){
                std::cout << "Case 1: SHEARWAVE" << std::endl;
                return u_R - shearWave;
            }else{
        #ifndef NDEBUG
                if(x_t < v){
                    std::cout << "Case 2: UR" << std::endl;

                    std::cerr << "!unsupported case where x/t < v is used in computeUR\n";
                }
        #endif
                return Vec2<RT>{0,0};
                //also called incase x_t < v
            }
        }
        else{
            //eq 28
            RT c_HR = v_R + sqrt(g * (eta_R + h_0));

            //eq 29
            RT c_TR = v + sqrt(g * (eta + h_0));

            // eq 30
            if (c_TR >= x_t && x_t >= v) {
                std::cout << "Case 3: SHEARWAVE: " << shearWave.first / 9.81 << ", " << shearWave.second / 9.81 << std::endl;

                return u_R - shearWave;
            } else if (c_HR >= x_t && x_t >= c_TR) {
                std::cout << "Case 4: URFAN" << std::endl;
                RT xhat_t = fabs(x_t-v);
                //eq 31
                Vec2<RT> u_RFan{pow(v_R - 2 * sqrt(g * (eta_R + h_0)) + xhat_t, 2)/9.0,
                                (v_R - 2 * sqrt(g * (eta_R + h_0)) - 2 * xhat_t) * pow(v_R - 2 * sqrt(g * (eta_R + h_0)) + xhat_t, 2)/27.0};
                return u_R - u_RFan;
            }else{
                std::cout << "Case 5: UR: " << u_R.first / 9.81 << ", " << u_R.second / 9.81 << std::endl;

                return Vec2<RT>{0,0};
            }
        }
    }
    
};
}