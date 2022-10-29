#pragma once
#include <vector>
#include <cmath>

using vec_2 = std::pair<double, double>;

void fwave_solve(vec_2 ql, vec_2 qr);

vec_2 roe_eigenvalue_solve(double h_Roe, double u_roe);

vec_2 flux(double h, double u);

vec_2 delta_flux(double hl, double ul, double hr, double ur);