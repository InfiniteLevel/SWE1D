#pragma once
#include <vector>
#include <cmath>
#include <assert.h>
#include "matrix_2x2.hpp"



namespace Solvers{
template <class RealType>
class FWaveSolver {
    public:
        using vec_2 = std::pair<RealType, RealType>;
        using vec_update = std::pair<vec_2, vec_2>;
        /**
         * @brief Wrapper method: Computes the Net-Updates of columns left and right to the edge 
         * in complience to the method signature used by WavePropagationBlock
         * 
         * @param h_l left hight column
         * @param h_r right hight column
         * @param hu_l momentum left column
         * @param hu_r momentum right column
         * @param b_1 bathymetry left column
         * @param b_2 bathymetry right column 
         * @param hNetUpdatesLeft hight change of left column
         * @param hNetUpdatesRight hight change of right column
         * @param huNetUpdatesLeft momentum change of left column
         * @param huNetUpdatesRight momentum change of left column
         * @param maxEdgeSpeed fastest absolute wave speed (Eigenvalue)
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
            maxEdgeSpeed = std::max(std::fabs(lambda_1), std::fabs(lambda_2));
            return vec_2{lambda_1, lambda_2};
         }

    private:
        
        static constexpr RealType g = 9.81;
        
        /**
         * @brief In-depth method that computes the Net-Updates of left and right finite volume column
         * 
         * @param q_l Quantities of the left Column (hight and momentum)
         * @param q_r Quantities of the right Column (hight and momentum)
         * @param lambda_1 Eigenvalue of the left-going wave
         * @param lambda_2 Eigenvalue of the right-going wave
         * @return vec_update [A-DQ,A+DQ], two Vectors returned as a pair.
         */
        vec_update fwave_solve(vec_2 q_l, vec_2 q_r, RealType& lambda_1, RealType& lambda_2) {

            RealType h_Roe{0.5 * (q_l.first + q_r.first)};
            //auto& [h_l,hu_l] = q_l; //TODO

            assert(q_l.first != 0);
            assert(q_r.first != 0);
            RealType u_l   = q_l.second / q_l.first;
            RealType u_r   = q_r.second / q_r.first;

            RealType sqrt_h_r        = sqrt(q_l.first);
            RealType sqrt_h_l        = sqrt(q_r.first);

            assert((sqrt_h_l + sqrt_h_r) != 0);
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
        
        /**
         * @brief Computes the Roe-Eigenvalues to approximate the true wave speed
         * 
         * @param h_roe Roe hight
         * @param u_roe particle velocity
         * @return vec_2 [lam1,lam2], a pair of both Roe-Eigenvalues
         */
        vec_2 roe_eigenvalue_solve(const RealType h_roe, const RealType u_roe) {
          assert((g * h_roe) >= 0);
          RealType root = sqrt(g * h_roe);
          return vec_2{u_roe - root, u_roe + root};
        }

        // input: h,u; not h,hu
        /**
         * @brief Applies the flux function to receive a 2x1 vector based on hight and velocity
         * 
         * @param h hight of the wave to the ocean ground
         * @param u velocity of the wave 
         * @return vec_2 [hu,0.5hu^2+gh^2], a vector, namely the flux function with set parameters
         */
        vec_2 flux(const RealType h, const RealType u) { return vec_2{h * u, h * u * u + 0.5 * g * h * h}; }

        /**
         * @brief Computes the difference between the right and left flux-funtion as f_r - f_l
         * 
         * @param hl hight of left column
         * @param ul velocity in left column
         * @param hr hight of right column
         * @param ur velocity in right column 
         * @return vec_2 The delta f between the right and left flux-function
         */
        vec_2 delta_flux(RealType hl, RealType ul, RealType hr, RealType ur) {
        vec_2 f_r = flux(hr, ur);
        vec_2 f_l = flux(hl, ul);
        return vec_2{f_r.first - f_l.first, f_r.second - f_l.second};
        }

        /**
         * @brief Computes the alpha-vector, [a_1,a_2]^T, based on the Roe Eigenvalues and the delta flux function
         * 
         * @param r_Roe_1 left Roe Eigenvalue
         * @param r_Roe_2 right Roe Eigenvalue
         * @param delta_flux delta flux function, previously calculated with f(q_r) and f(q_l)
         * @return vec_2 [a_1,a_2]^T, the Eigencoefficients of the corresponding Eigenvectors
         */
        vec_2 cal_alphas(vec_2 r_Roe_1, vec_2 r_Roe_2, vec_2 delta_flux) {
          matrix_2x2 m{r_Roe_1.first, r_Roe_2.first, r_Roe_1.second, r_Roe_2.second};
          m.inverse();
          return m * delta_flux;
        }

};
}