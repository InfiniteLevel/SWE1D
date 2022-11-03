#pragma once
#include "Vec2.hpp"
#include <assert.h>
#include <memory>

template <class RT>
class Matrix2x2 {
    public:
    /**
     * @brief Construct a new 2x2 matrix [Row,Column]
     * (0,0 | 0,1)  
     * (1,0 | 1,1)
     * @param a Entry [0,0]
     * @param b Entry [0,1]
     * @param c Entry [1,0]
     * @param d Entry [1,1]
     */
      Matrix2x2(RT a, RT b, RT c, RT d) {
        data_    = std::unique_ptr<RT[]>(new RT[4]);
        data_[0] = a;
        data_[1] = b;
        data_[2] = c;
        data_[3] = d;
        }

        /**
         * @brief invert the matrix-object.
         *
         */
        void inverse(){
          RT coefficient = data_[0] * data_[3] - data_[1] * data_[2];
          assert(coefficient != 0);
          coefficient = 1 / coefficient;
          std::unique_ptr<RT[]> inverse_matrix(new RT[4]);
          inverse_matrix[0] = coefficient * data_[3];
          inverse_matrix[1] = coefficient * data_[1] * (-1);
          inverse_matrix[2] = coefficient * data_[2] * (-1);
          inverse_matrix[3] = coefficient * data_[0];
          data_             = std::move(inverse_matrix);
        }



        /**
         * @brief Retrieve matrix content at concrete indices
         * 
         * @param i1 Row index
         * @param i2 Column index
         * @return RT Content of cell [i1,i2]
         */
        RT get(size_t i1, size_t i2) {
          //Todo: maybe make prettier
          /*
          //Bounds check:
          //Theoretically undefined behavior for negative inputs (C++ standard), therefore fix signature
          if(((i1>>1) != 0) || ((i2>>1) != 0)){
            throw std::exception();
          }
          //Strided data_-Access:
          return data_[i1*2+i2];
          */

          if (i1 == 0) {
            if (i2 == 0) {
              return data_[0];
            } else if (i2 == 1) {
              return data_[1];
            }
          }

          else if (i1 == 1) {
            if (i2 == 0) {
              return data_[2];
            } else if (i2 == 1) {
              return data_[3];
            }
          }

          throw std::exception();
        }

        /**
         * @brief Wrapper method for retrieving matrix content; Accepts the indices as int-pair 
         * @param i The int-std::pair
         * @return RT Content of cell [pair.first,pair.second]
         */
        RT get(std::pair<size_t, size_t> (i)) {
          return get(i.first, i.second);
        }


        Vec2<RT> operator*(const Vec2<RT> v) const{
            return Vec2<RT>{data_[0]*v.first + data_[1]*v.second, data_[2]*v.first+ data_[3]*v.second};
        }
      private:
        std::unique_ptr<RT[]> data_;
};