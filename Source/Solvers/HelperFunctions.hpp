#pragma once
#include "Matrix2x2.hpp"
#include <cmath>
#include <cassert>
#include <iostream>

namespace Flux{
  /**
         * @brief Applies the flux function to receive a 2x1 vector based on height and velocity
         *
         * @param h height of the wave to the ocean ground
         * @param u velocity of the wave
         * @return Vec2 [hu,0.5hu^2+gh^2], a vector, namely the flux function with set parameters
   */
  template <class RT>
  Vec2<RT> flux(const RT h, const RT u) {
    constexpr RT g{9.81};
    return Vec2<RT>{h * u, h * u * u + 0.5 * g * h * h};
  }

  /**
         * @brief Computes the difference between the right and left flux-funtion as f_r - f_l
         *
         * @param hl height of left column
         * @param ul velocity in left column
         * @param hr height of right column
         * @param ur velocity in right column
         * @return Vec2 The delta f between the right and left flux-function
   */
  template<class RT>
  Vec2<RT> deltaFlux(const RT hl, const RT ul, const RT hr, const RT ur) {
    Vec2<RT> f_r = flux(hr, ur);
    Vec2<RT> f_l = flux(hl, ul);
    return Vec2<RT>{f_r.first - f_l.first, f_r.second - f_l.second};
  }

  /**
         * @brief Computes the alpha-vector, [a_1,a_2]^T, based on the Roe Eigenvalues and the delta flux function
         *
         * @param r_Roe_1 left Roe Eigenvalue
         * @param r_Roe_2 right Roe Eigenvalue
         * @param delta_flux delta flux function, previously calculated with f(q_r) and f(q_l)
         * @return Vec2 [a_1,a_2]^T, the Eigencoefficients of the corresponding Eigenvectors
   */
  template<class RT>
  Vec2<RT> alphaVector(Vec2<RT> r_Roe_1, Vec2<RT> r_Roe_2, Vec2<RT> delta_flux) {
    Matrix2x2 m{r_Roe_1.first, r_Roe_2.first, r_Roe_1.second, r_Roe_2.second};
    m.inverse();
    return m * delta_flux;
  }
  /**
   * @brief Calculate the bathymetry term specified in equation 3 in assignment 2 to be subtracted from deltaFlux as specified in equation 2 in assignment 2
   * 
   * @tparam RT the RealType used (e.g. double)
   * @param b_l bathymetry of the left column
   * @param b_r bathymetry of the right column
   * @param h_l height of the left column
   * @param h_r height of the right column
   * @return Vec2<RT> the bathymetry term as a vector
   */
  template<class RT>
  Vec2<RT> bathymetryTerm(RT b_l, RT b_r, RT h_l, RT h_r){
    constexpr RT g{9.81};
    return Vec2<RT>{0, -g * (b_r - b_l) * ((h_l + h_r) / 2)};
  }

}

namespace Eigenvalues {
  /**
         * @brief Computes the Roe-Eigenvalues to approximate the true wave speed
         *
         * @param h_roe Roe height
         * @param u_roe particle velocity
         * @return Vec2 [lam1,lam2], a pair of both Roe-Eigenvalues
   */
  template<class RT>
  Vec2<RT> roeEigenvalues(const RT h_roe, const RT u_roe) {
    constexpr RT g{9.81};

    assert((g * h_roe) >= 0);
    RT root = sqrt(g * h_roe);
    return Vec2<RT>{u_roe - root, u_roe + root};
  }
}

namespace exactRiemannSolve{

template <class RT>
RT f(RT eta, RT eta_LR, RT h_0){
  constexpr RT g{9.81};
  if(eta <= eta_LR){
    return 2*(sqrt(g*(eta + h_0)) - sqrt(g*(eta_LR + h_0)));
  }else{
    return (eta - eta_LR) * sqrt((g/2)*(((eta + h_0) + (eta_LR + h_0))/((eta + h_0) * (eta_LR + h_0))));
  }
}

template <class RT>
RT f_derivative(RT eta, RT eta_LR, RT h_0) {
  constexpr RT g{9.81};
  if (eta <= eta_LR){
    return g / sqrt(g * (eta + h_0));
  } else {
    return (g * (2 * eta * eta + eta * (eta_LR + 5 * h_0) + eta_LR * eta_LR + 3 * eta_LR * h_0 + 4 * h_0 * h_0)) /
      (2 * sqrt(2) * (eta + h_0)*(eta + h_0) * (eta_LR + h_0) * sqrt((g * (eta + eta_LR + 2 * h_0)) / ((eta + h_0)*(eta_LR + h_0))));
  }
}

template <class RT>
RT complete_function(RT eta, RT eta_L, RT eta_R, RT v_L, RT v_R, RT h_0){
  return f(eta, eta_L, h_0) + f(eta, eta_R, h_0) + v_R - v_L;
}

template <class RT>
RT complete_function_derivative(RT eta, RT eta_L, RT eta_R, RT h_0){
  return f_derivative(eta, eta_L, h_0) + f_derivative(eta, eta_R, h_0);
}

template <class RT>
RT newton_solve(RT eta_L, RT eta_R, RT v_L, RT v_R,RT h_0, RT accuracy){
    size_t maxIterations = 500;

    RT eta = (eta_L + eta_R)/2;
    
    for (size_t i = 0; i < maxIterations; ++i) {
      RT result = complete_function(eta,eta_L,eta_R,v_L,v_R,h_0);
      if (fabs(result) <= accuracy) {
        return eta;
      }
      eta =  eta - (result / complete_function_derivative(eta,eta_L,eta_R,h_0));
    }
    std::cout << "newton_solve didn't converge to the desired accuracy\n";
    return eta;
}
  
}