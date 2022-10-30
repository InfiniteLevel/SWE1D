#pragma once
#include <vector>
#include <cmath>
#include "matrix_2x2.hpp"



namespace Solvers{
template <class RealType>
class FWaveSolver {
    public:
        using vec_2 = std::pair<RealType, RealType>;
        using vec_update = std::pair<vec_2, vec_2>;
        /**
         * @brief Beschreibung
         * 
         * @param h_l left hight
         * @param h_r 
         * @param hu_l 
         * @param hu_r 
         * @param b_1 
         * @param b_2 
         * @param hNetUpdatesLeft 
         * @param hNetUpdatesRight 
         * @param huNetUpdatesLeft 
         * @param huNetUpdatesRight 
         * @param maxEdgeSpeed 
         * @return vec_2 
         */
        vec_2 computeNetUpdates(RealType h_l, RealType h_r, RealType hu_l, RealType hu_r, RealType b_1, RealType b_2,
         RealType& hNetUpdatesLeft, RealType& hNetUpdatesRight, RealType& huNetUpdatesLeft, RealType& huNetUpdatesRight, RealType& maxEdgeSpeed){ 
            RealType lambda_1;
            RealType lambda_2;
            vec_update solution = fwave_solve(vec_2{h_l,hu_l}, vec_2{h_r,hu_r}, lambda_1, lambda_2);
            hNetUpdatesLeft = solution.first.first;
            huNetUpdatesLeft = solution.first.second;
            hNetUpdatesRight = solution.second.first;
            huNetUpdatesRight = solution.second.second;
            

            if(lambda_1 < 0 && lambda_2 < 0){
                lambda_2 = 0;
            }else if(lambda_1 > 0 && lambda_2 > 0){
                lambda_1 = 0;
            }
            maxEdgeSpeed = std::max(std::abs(lambda_1), std::abs(lambda_2));
            return vec_2{lambda_1, lambda_2};
         }

    private:
        
        constexpr RealType g = 9.81;
        
        vec_update fwave_solve(vec_2 q_l, vec_2 q_r, RealType& lambda_1, Realtype& lambda_2) {

            RealType h_Roe{0.5 * (q_l.first + q_r.first)};
            //auto& [h_l,hu_l] = q_l; //TODO
            RealType u_l   = q_l.second / q_l.first;
            RealType u_r   = q_r.second / q_r.first;

            RealType sqrt_h_r        = sqrt(q_l.first);
            RealType sqrt_h_l        = sqrt(q_r.first);
            RealType u_Roe           = (u_l * sqrt_h_l + (u_r * sqrt_h_r)) / (sqrt_h_l + sqrt_h_r);
            vec_2  roe_eigenvalues = roe_eigenvalue_solve(h_Roe, u_Roe);
            //return Lambdas by reference (return parameter)
            lambda_1 = roe_eigenvalues.first;
            lambda_2 = roe_eigenvalues.second;

            vec_2  r_Roe_1{1, roe_eigenvalues.first};
            vec_2  r_Roe_2{1, roe_eigenvalues.second};

            vec_2 alphas = cal_alphas(r_Roe_1, r_Roe_2, delta_flux(q_l.first, u_l, q_r.first, u_r));

            //multiply r_Roe_1 by alpha_1, the first entry in the alphas vector
            vec_2 z_1{r_Roe_1.first*alphas.first, r_Roe_1.second*alphas.first};
            //multiply r_Roe_2 by alpha_2 the second entry in the alphas vector
            vec_2 z_2{r_Roe_2.first*alphas.second, r_Roe_2.second*alphas.second};

            //the first entry is the left update, the second one the right update
            vec_update solution {vec_2{0,0}, vec_2{0,0}};

            //distinguish between positive and negative eigenvalues and add the Z_ps to the corresponding update vectors
                if(roe_eigenvalues.first < 0){
                    solution.first = z_1;
                }else if(roe_eigenvalues.first > 0){
                    solution.second = z_1;
                }
                if(roe_eigenvalues.second < 0){
                    solution.first = vec_2{solution.first.first + z_2.first, solution.first.second + z_2.second};
                }else if(roe_eigenvalues.second > 0){
                    solution.second = vec_2{solution.second.first + z_2.first, solution.second.second + z_2.second};
                }
                return solution;
        }
        // TODO: Evtl fix return value
        vec_2 roe_eigenvalue_solve(const RealType h_Roe, const RealType u_roe) {
          RealType root = sqrt(g * h_Roe);
          return vec_2{u_roe - root, u_roe + root};
        }
        // input: h,u; not h,hu
        vec_2 flux(const RealType h, const RealType u) { return vec_2{h * u, h * u * u + 0.5 * g * h * h}; }

        vec_2 delta_flux(RealType hl, RealType ul, RealType hr, RealType ur) {
        vec_2 f_r = flux(hr, ur);
        vec_2 f_l = flux(hl, ul);
        return vec_2{f_r.first - f_l.first, f_r.second - f_l.second};
        }

        vec_2 cal_alphas(vec_2 r_Roe_1, vec_2 r_Roe_2, vec_2 delta_flux) {
          matrix_2x2 m{r_Roe_1.first, r_Roe_2.first, r_Roe_1.second, r_Roe_2.second};
          m.inverse();
          return m * delta_flux;
        }

};
};