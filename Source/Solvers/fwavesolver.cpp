#include "fwavesolver.h"

#include "matrix_2x2.cpp"

const double g = 9.81;

vec_update fwave_solve(const vec_2 q_l, const vec_2 q_r) {

  double h_Roe = 0.5 * (q_l.first + q_r.first);
  double u_l   = q_l.second / q_l.first;
  double u_r   = q_r.second / q_r.first;

  double sqrt_h_r        = sqrt(q_l.first);
  double sqrt_h_l        = sqrt(q_r.first);
  double u_Roe           = (u_l * sqrt_h_l + (u_r * sqrt_h_r)) / (sqrt_h_l + sqrt_h_r);
  vec_2  roe_eigenvalues = roe_eigenvalue_solve(h_Roe, u_Roe);
  vec_2  r_Roe_1         = vec_2{1, roe_eigenvalues.first};
  vec_2  r_Roe_2         = vec_2{1, roe_eigenvalues.second};

  vec_2 alphas = cal_alphas(r_Roe_1, r_Roe_2, delta_flux(q_l.first, u_l, q_r.first, u_r));

  //multiply r_Roe_1 by alpha_1, the first entry in the alphas vector
  vec_2 z_1 = vec_2{r_Roe_1.first*alphas.first, r_Roe_1.second*alphas.first};
  //multiply r_Roe_2 by alpha_2 the second entry in the alphas vector
  vec_2 z_2 = vec_2{r_Roe_2.first*alphas.second, r_Roe_2.second*alphas.second};

  //the first entry is the left update, the second one the right update
  vec_update solution {vec_2{0,0}, vec_2{0,0}};

  //distinguish between positive and negative eigenvalues and add the Z_ps to the corresponding update vectors
    if(roe_eigenvalues.first < 0){
        solution.first = z_1;
    }else{
        solution.second = z_1;
    }
    if(roe_eigenvalues.second < 0){
        solution.first = vec_2{solution.first.first + z_2.first, solution.first.second + z_2.second};
    }else{
        solution.second = vec_2{solution.second.first + z_2.first, solution.second.second + z_2.second};
    }
    return solution;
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