#include <vector>
#include <cmath>

using vec = std::pair<double, double>;

void fwave_solve(vec ql, vec qr);

vec roe_eigenvalue_solve(double h_Roe, double u_roe);