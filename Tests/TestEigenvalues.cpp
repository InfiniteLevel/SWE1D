#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "Tools/RealType.hpp"
#include "Solvers/HelperFunctions.hpp"

RealType tolerance = 0.0000001;

TEST_CASE("Correct roe eigenvalue computations", "[eigenvalue]") {
  RealType h_roe = GENERATE(0, 1.1, 2, 4.229, 9.103);
  RealType u_roe = GENERATE(0, 3.2, 5.1383, -1.24);
  RealType g = 9.81;

  Vec2<RealType> sol = Eigenvalues::roeEigenvalues(h_roe*h_roe*g, u_roe);

  RealType expected_first = u_roe - h_roe*g;
  RealType expected_second = u_roe + h_roe*g;

  REQUIRE_THAT(sol.first, Catch::Matchers::WithinAbs(expected_first, tolerance));
  REQUIRE_THAT(sol.second, Catch::Matchers::WithinAbs(expected_second, tolerance));

}