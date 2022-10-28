
#include "fwavesolver.h"

class two_by_two_matrix {
    public:
        //first row
        double a;
        double b;
        //second row
        double c;
        double d;

        void inverse(){
            double coefficient = 1 / (a * d - b * c);
            double a_new = coefficient * d;
            double b_new = coefficient * (-b);
            double c_new = coefficient * (-c);
            double d_new = coefficient * a;
            a = a_new;
            b = b_new;
            c = c_new;
            d = d_new;
        }


        vec matrixVectorMul (vec v){
            return vec{a*v.first + b*v.second,c*v.first+d*v.second};
        }
};