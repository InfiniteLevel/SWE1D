#include "fwavesolver.h"

#include "matrix_2x2.cpp"

const double g = 9.81;

void fwave_solve(const vec_2 q_l, const vec_2 q_r) {

  double h_Roe = 0.5 * (q_l.first + q_r.first);
  double u_l   = q_l.second / q_l.first;
  double u_r   = q_r.second / q_r.first;

  double sqrt_h_r        = sqrt(q_l.first);
  double sqrt_h_l        = sqrt(q_r.first);
  double u_Roe           = (u_l * sqrt_h_l + (u_r * sqrt_h_r)) / (sqrt_h_l + sqrt_h_r);
  vec_2  roe_eigenvalues = roe_eigenvalue_solve(h_Roe, u_Roe);
  vec_2  r_Roe_1         = vec_2{1, roe_eigenvalues.first};
  vec_2  r_Roe_2         = vec_2{1, roe_eigenvalues.second};
}
// TODO: Evtl fix return value
vec_2 roe_eigenvalue_solve(const double h_Roe, const double u_roe) {
  double root = sqrt(g * h_Roe);
  return vec_2{u_roe - root, u_roe + root};
}
// input: h,u; not h,hu
vec_2 flux(const double h, const double u) { return vec_2{h * u, h * u * u + 0.5 * g * h * h}; }

vec_2 delta_flux(double hl, double ul, double hr, double ur) {
  vec_2 f_r = flux(hr, ur);
  vec_2 f_l = flux(hl, ul);
  return vec_2{f_r.first - f_l.first, f_r.second - f_l.second};
}

vec_2 cal_alphas(vec_2 r_Roe_1, vec_2 r_Roe_2, vec_2 delta_flux) {
  matrix_2x2 m{r_Roe_1.first, r_Roe_2.first, r_Roe_1.second, r_Roe_2.second};
  m.inverse();
  return m * delta_flux;
}