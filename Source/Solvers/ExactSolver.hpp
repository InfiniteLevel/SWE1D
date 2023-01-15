#pragma once
#include <cmath>
#include <vector>
#include "HelperFunctions.hpp"
#include "Matrix2x2.hpp"
#include "Vec2.hpp"
#include <cassert>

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
        VecUpdate exactSolve(RT eta_L, RT eta_R, RT v_L, RT v_R, RT h_0, RT x_t){
            
            // TODO evaluate which accuracy is beneficial
            RT eta = exactRiemannSolve::newton_solve(eta_L, eta_R, v_L, v_R, h_0, RT(0.1));
            // possibly have to take the sqrt of eta (See eq. 21)
            
            RT v = RT(0.5) * (v_L + v_R) + RT(0.5) * 
                    (exactRiemannSolve::f(eta, eta_R, h_0) - exactRiemannSolve::f(eta, eta_L, h_0));
            
            //TODO: maybe not -x_t
            return VecUpdate{computeUL(eta, eta_L, v_L, v, h_0, -x_t),computeUR(eta, eta_R, v_R, v, h_0, x_t)};
        }

    private:
    Vec2<RT> computeUL(RT eta, RT eta_L, RT v_L, RT v, RT h_0, RT x_t){
        // TODO replace with actual value of x/t for equ. 27 and following!
        constexpr RT g{9.81};
        Vec2<RT> shearWave = g * Vec2<RT> {eta + h_0, (eta + h_0)*v};
        Vec2<RT> u_L = g * Vec2<RT>{eta_L + h_0, (eta_L + h_0) * v_L};
        if(eta > eta_L){
            //eq 26,27
            RT c_L = v_L - sqrt(g * (eta_L + h_0))* sqrt((((eta + h_0) + (eta_L + h_0)) * (eta + h_0))/(2 * std::pow(eta_L + h_0, 2)));

            if(c_L <= x_t && x_t <= v){
                return shearWave;
            }else{
                #ifndef NDEBUG
                if(x_t > v){
                    std::cerr << "!unsupported case where x/t > v is used in computeUL\n";
                }
                #endif
                return u_L;
                //also called incase x_t > v
            }
        }
        else{
            //eq 28
            RT c_HL = v_L - sqrt(g * (eta_L + h_0));
            
            //eq 29
            RT c_TL = v - sqrt(g * (eta - h_0));

            // eq 30
            if (c_TL <= x_t && x_t <= v) {
                return shearWave;
            } else if (c_HL <= x_t <= c_TL) {
                //eq 31
                Vec2<RT> u_LFan{(1/9) * pow(v_L + 2 * sqrt(g * (eta_L + h_0)) - v, 2),
                    (1/27) * (v_L + 2 * sqrt(g * (eta_L + h_0)) + 2 * v) * pow(v_L + 2 * sqrt(g * (eta_L + h_0)) - v, 2)};
                return u_LFan;
            }else{
                return u_L;
            }
        }
    }
    
    Vec2<RT> computeUR(RT eta, RT eta_R, RT v_R, RT v, RT h_0, RT x_t = 0){
        // TODO replace with actual value of x/t for equ. 27 and following!
        Vec2<RT> shearWave = g * Vec2<RT> {eta + h_0, (eta + h_0)*v};
        Vec2<RT> u_R = g * Vec2<RT>{eta_R + h_0, (eta_R + h_0) * v_R};
        if(eta > eta_R){
            //eq 26,27
            //TODO: ! Changed signedness from v_R - ... to + as this is now the right case. Revisit this, possibly change the directions of the >=/> back to <=/<
            RT c_R = v_R + sqrt(g * (eta_R + h_0))* sqrt((((eta + h_0) + (eta_R + h_0)) * (eta + h_0))/(2 * std::pow(eta_R + h_0, 2)));

            if(c_R >= x_t && x_t >= v){
                return shearWave;
            }else{
                #ifndef NDEBUG
                if(x_t < v){
                    std::cerr << "!unsupported case where x/t < v is used in computeUR\n";
                }
                #endif
                return u_R;
                //also called incase x_t < v
            }
        }
        else{
            //eq 28
            RT c_HR = v_R + sqrt(g * (eta_R + h_0));
            
            //eq 29
            RT c_TR = v + sqrt(g * (eta - h_0));

            // eq 30
            if (c_TR >= x_t && x_t >= v) {
                return shearWave;
            } else if (c_HR >= x_t >= c_TR) {
                //eq 31
                //TODO: Maybe change signedness of the u_RFan, but more guessing. 
                Vec2<RT> u_RFan{(1/9) * pow(v_R + 2 * sqrt(g * (eta_R + h_0)) - v, 2),
                    (1/27) * (v_R + 2 * sqrt(g * (eta_R + h_0)) + 2 * v) * pow(v_R + 2 * sqrt(g * (eta_R + h_0)) - v, 2)};
                return u_RFan;
            }else{
                return u_R;
            }
        }
    }
};
}