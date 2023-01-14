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
        void exactSolve(RT eta_L, RT eta_R, RT v_L, RT v_R, RT h_0){
            constexpr RT g{9.81};
            Vec2<RT> u_L{eta_L + h_0, (eta_L + h_0)*v_L};
            Vec2<RT> u_R{eta_R + h_0, (eta_R + h_0)*v_R};
            u_L = g * u_L;
            u_R = g * u_R;
            // TODO evaluate which accuracy is beneficial
            RT eta = exactRiemannSolve::newton_solve(eta_L, eta_R, v_L, v_R, h_0, RT(0.1));
            // possibly have to take the sqrt of eta (See eq. 21)
            
            RT v = RT(0.5) * (v_L + v_R) + RT(0.5) * 
                    (exactRiemannSolve::f(eta, eta_R, h_0) - exactRiemannSolve::f(eta, eta_L, h_0));
            
            RT c_HL = v_L - sqrt(g * (eta_L + h_0));
            
            RT c_TL = v - sqrt(g * (eta - h_0));

        }
    private:

};
}