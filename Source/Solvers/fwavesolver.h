#pragma once
#include <vector>
#include <cmath>

using vec_2 = std::pair<double, double>;
using vec_update = std::pair<vec_2, vec_2>;

vec_update fwave_solve(vec_2 ql, vec_2 qr);

vec_2 roe_eigenvalue_solve(double h_Roe, double u_roe);

vec_2 flux(double h, double u);

vec_2 delta_flux(double hl, double ul, double hr, double ur);

vec_2 cal_alphas(vec_2 r_Roe_1, vec_2 r_Roe_2, vec_2 delta_flux);