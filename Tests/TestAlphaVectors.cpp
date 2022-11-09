#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "Tools/RealType.hpp"
#include "Solvers/HelperFunctions.hpp"

RealType tolerance = 0.0000001;

TEST_CASE("Correct alpha values with 2 roe eigenvalues", "[fwave, alpha]") {
  RealType eigenvalue_1 = GENERATE(1, 1.5, 2, 4.70001);
  RealType eigenvalue_2 = GENERATE(1.7, 2.3, 2.6, 2.9);

  RealType flux_1 = GENERATE(1.1, 2.2, 3.3, 4.4);
  RealType flux_2 = GENERATE(0.2, 0.9, 3.256);

  RealType inversed_matrix_coefficient = 1 / (eigenvalue_2 - eigenvalue_1);
  RealType expected_a1 = inversed_matrix_coefficient * (eigenvalue_2 * flux_1 - flux_2);
  RealType expected_a2 = inversed_matrix_coefficient * (-eigenvalue_1 * flux_1 + flux_2);

  Vec2<RealType> alphas = Flux::alphaVector(Vec2<RealType>{1, eigenvalue_1},
                                            Vec2<RealType>{1, eigenvalue_2},
                                            Vec2<RealType>{flux_1, flux_2});

  REQUIRE_THAT(alphas.first, Catch::Matchers::WithinAbs(expected_a1, tolerance));
  REQUIRE_THAT(alphas.second, Catch::Matchers::WithinAbs(expected_a2, tolerance));

}