
#pragma once
#include <cassert>
#include <cmath>
#include <iostream>

#include "Matrix2x2.hpp"
namespace exactSolverNewtonScheme {
  /**
   * Equation (x) or eq x refers to the xth equation of the "Well-Balanced Finite-Volume Model for Long-Wave Runup"
   * paper by Wei et al.
   */
  /**
   * fl and fr as in equation (22) and (23), these functions are identical
   *
   * @tparam RT
   * @param eta eta
   * @param eta_LR eta_L or eta_R
   * @param h_0 h_0
   * @return the computed value, if the parameters are substituted by the given arguments in the function
   */
  template <class RT>
  RT f(RT eta, RT eta_LR, RT h_0) {
    constexpr RT g{9.81};
    if (eta <= eta_LR) {
      return 2 * (sqrt(g * (eta + h_0)) - sqrt(g * (eta_LR + h_0)));
    } else {
      return (eta - eta_LR) * sqrt((g / 2) * (((eta + h_0) + (eta_LR + h_0)) / ((eta + h_0) * (eta_LR + h_0))));
    }
  } /**
     * derivative of f
     *
     * @param eta eta
     * @param eta_LR eta_L or eta_R
     * @param h_0 h0
     * @return the computed value, if the parameters are substituted by the given arguments in the derived function
     */
  template <class RT>
  RT f_derivative(RT eta, RT eta_LR, RT h_0) {
    constexpr RT g{9.81};
    if (eta <= eta_LR) {
      return g / sqrt(g * (eta + h_0));
    } else {
      return (g * (2 * eta * eta + eta * (eta_LR + 5 * h_0) + eta_LR * eta_LR + 3 * eta_LR * h_0 + 4 * h_0 * h_0))
             / (2 * sqrt(2) * (eta + h_0) * (eta + h_0) * (eta_LR + h_0) * sqrt((g * (eta + eta_LR + 2 * h_0)) / ((eta + h_0) * (eta_LR + h_0))));
    }
  } /**
     * the complete function to set equal to 0 as in equation (21)
     *
     * @tparam RT
     * @param eta eta
     * @param eta_L eta_L
     * @param eta_R era_R
     * @param v_L u_L
     * @param v_R u_R
     * @param h_0 h0
     * @return the computed value, if the parameters are substituted by the given arguments in the function
     */
  template <class RT>
  RT complete_function(RT eta, RT eta_L, RT eta_R, RT v_L, RT v_R, RT h_0) {
    return f(eta, eta_L, h_0) + f(eta, eta_R, h_0) + v_R - v_L;
  } /**
     * the derivative of the complete function
     *
     * @tparam RT
     * @param eta eta
     * @param eta_L eta_L
     * @param eta_R eta_R
     * @param h_0 h0
     * @return the computed value, if the parameters are substituted by the given arguments in the derived function
     */
  template <class RT>
  RT complete_function_derivative(RT eta, RT eta_L, RT eta_R, RT h_0) {
    return f_derivative(eta, eta_L, h_0) + f_derivative(eta, eta_R, h_0);
  } /**
     * the newton solver for equation (21)
     *
     * @tparam RT
     * @param eta_L eta_L
     * @param eta_R eta_R
     * @param v_L u_L
     * @param v_R u_R
     * @param h_0 h0
     * @param accuracy the desired accuracy i.e. how close to the zero of the function the value has to be
     * @return eta*
     */
  template <class RT>
  RT newton_solve(RT eta_L, RT eta_R, RT v_L, RT v_R, RT h_0, RT accuracy) {
    // set a maximum iteration amount, such that the function doesn't run infinitely, if it fails to converge
    size_t maxIterations = 500;

    RT eta = (eta_L + eta_R) / 2;

    for (size_t i = 0; i < maxIterations; ++i) {
      RT result = complete_function(eta, eta_L, eta_R, v_L, v_R, h_0);
      if (fabs(result) <= accuracy) {
        return eta;
      }
      eta = eta - (result / complete_function_derivative(eta, eta_L, eta_R, h_0));
    }
#ifndef NDEBUG
    std::cout << "newton_solve didn't converge to the desired accuracy\n";
#endif
    return eta;
  }
} // namespace exactSolverNewtonScheme