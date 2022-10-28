#include "fwavesolver.h"
#include "two_by_two_matrix.cpp"

const double g = 9.81;


void fwave_solve(vec q_l, vec q_r){

    double h_Roe = 0.5 *(q_l.first+q_r.first);
    double u_l = q_l.second/q_l.first;
    double u_r = q_r.second/q_r.first;

    double sqrt_h_r = sqrt(q_l.first);
    double sqrt_h_l = sqrt(q_r.first);
    double u_Roe = (u_l * sqrt_h_l + (u_r * sqrt_h_r))/(sqrt_h_l + sqrt_h_r);
    vec roe_eigenvalues = roe_eigenvalue_solve(h_Roe, u_Roe);
    vec r_Roe_1 = vec{1, roe_eigenvalues.first}; 
    vec r_Roe_2 = vec{1, roe_eigenvalues.second};



}
//TODO: Evtl fix return value
vec roe_eigenvalue_solve(double h_Roe, double u_roe){
    double root = sqrt(g*h_Roe);
    return vec{u_roe - root, u_roe + root};
}
//input: h,u; not h,hu
vec flux(double h, double u) {
    return vec{h * u,
    h * u * u + 0.5 * g * h * h};
    
}

vec delta_flux(double hl, double ul, double hr, double ur){
    vec f_r = flux(hr, ur);
    vec f_l = flux(hl, ul);
    return vec{f_r.first - f_l.first, f_r.second - f_l.second};
}

vec cal_alphas(vec r_Roe_1, vec r_Roe_2, vec delta_flux){
    two_by_two_matrix m{r_Roe_1.first, r_Roe_2.first, r_Roe_1.second, r_Roe_2.second};
    m.inverse();
    return m*delta_flux;
}
/**
double inverse_2x2_matrix(double m[2][2]){
    //double a = m[0][0];
    //double b = m[0][1];
    //double c = m[1][0];
    //double d = m[1][1];

    double coefficient = 1 / (a*d - b*c);
    double m_inv[2][2];
    m_inv[0][0] = coefficient * d;
    m_inv[0][1] = coefficient * c * (-1);
    m_inv[1][0] = coefficient * b * (-1);
    m_inv[1][1] = coefficient * a;


    return m_inv;
}
*/