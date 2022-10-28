#include "fwavesolver.h"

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