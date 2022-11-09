#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "Tools/RealType.hpp"
#include "Solvers/HelperFunctions.hpp"

RealType tolerance = 0.0000001;

TEST_CASE("Correct flux values", "[flux]") {
  RealType h = GENERATE(1, 2, 3, 4);
  RealType u = GENERATE(5, 6, 7, 8);

  RealType expected_hu = h * u;
  RealType g = 9.81;
  RealType expected_term = expected_hu * u + 0.5 * g * h * h;

  Vec2<RealType> sol = Flux::flux(h, u);

  REQUIRE_THAT(sol.first, Catch::Matchers::WithinAbs(expected_hu, tolerance));
  REQUIRE_THAT(sol.second, Catch::Matchers::WithinAbs(expected_term, tolerance));
}

TEST_CASE("Correct delta flux values", "[flux]") {
  RealType h_l = GENERATE(0.1, 0.2, 0.3);
  RealType u_l = GENERATE(0.4, 0.5, 0.6);
  RealType h_r = GENERATE(1, 3, 5);
  RealType u_r = GENERATE(2, 4, 6);

  Vec2<RealType> flux_l = Flux::flux(h_l, u_l);
  Vec2<RealType> flux_r = Flux::flux(h_r, u_r);

  RealType expected_first = flux_r.first - flux_l.first;
  RealType expected_second = flux_r.second - flux_l.second;

  Vec2<RealType> sol = Flux::deltaFlux(h_l, u_l, h_r, u_r);

  REQUIRE_THAT(sol.first, Catch::Matchers::WithinAbs(expected_first, tolerance));
  REQUIRE_THAT(sol.second, Catch::Matchers::WithinAbs(expected_second, tolerance));
}