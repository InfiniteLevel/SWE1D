#include "FWaveSolver.hpp"
#include <memory>

template <class RealType>
class matrix_2x2 {
    public:
      matrix_2x2(RealType a, RealType b, RealType c, RealType d) {
          _data = std::unique_ptr<RealType[]>(new RealType[4]);
          _data[0] = a;
          _data[1] = b;
          _data[2] = c;
          _data[3] = d;
        }

        void inverse(){
            RealType coefficient = 1 / (_data[0] * _data[3] - _data[1] * _data[2]);
            std::unique_ptr<RealType[]> inverse_matrix(new RealType[4]);
            inverse_matrix[0] = coefficient * _data[3];
            inverse_matrix[1] = coefficient * _data[1] * (-1);
            inverse_matrix[2] = coefficient * _data[2] * (-1);
            inverse_matrix[3] = coefficient * _data[0];
            _data = std::move(inverse_matrix);
        }


        //Todo: maybe make prettier
        // Matrix indices:
        // (00, 01)
        // (10, 11)
        RealType get(int i1, int i2) {
          if (i1 == 0) {
            if (i2 == 0) {
              return _data[0];
            } else if (i2 == 1) {
              return _data[1];
            }
          }

          else if (i1 == 1) {
            if (i2 == 0) {
              return _data[2];
            } else if (i2 == 1) {
              return _data[3];
            }
          }

          throw std::exception();
        }

        RealType get(std::pair<int, int> (i)) {
          return get(i.first, i.second);
        }

        //maybe Solvers::FWaveSolver<RealType>::vec2
        Solvers::vec2 operator*(const vec_2 v) const{
            return vec_2{_data[0]*v.first + _data[1]*v.second,
                       _data[2]*v.first+_data[3]*v.second};
        }
      private:
        std::unique_ptr<RealType[]> _data;
        int dim_x = 2; // for maybe extending it in the future to a general matrix class
        int dim_y = 2;
};