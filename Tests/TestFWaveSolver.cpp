#include "Solvers/FWaveSolver.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <memory>
#include "Tools/RealType.hpp"

RealType tolerance = 0.0000001;


TEST_CASE("Correct calculations of F-Wave updates", "[fwave]") {
  std::unique_ptr<double[]> updates(new double[4]);
  Solvers::FWaveSolver<double> solver;


  SECTION("same states") {
    RealType max_speed = 0;
    RealType h = GENERATE(1, 1.23, 6.245);
    RealType hu = GENERATE(0, 1.1, 2.2, 3.3);
    solver.computeNetUpdates(h, h, hu, hu, 0, 0, updates[0], updates[1], updates[2], updates[3], max_speed);
    for (size_t i=0; i<4; i++) {
      REQUIRE_THAT(updates[i], Catch::Matchers::WithinAbs(0, tolerance));
    }
  }

  SECTION("supersonic problem (positive)") {
    RealType h_l = 20;
    RealType hu_l = h_l * 50;
    RealType h_r = 25;
    RealType hu_r = h_r * 45;
    RealType maxEdgeSpeed = 0;
    solver.computeNetUpdates(
      h_l, h_r, hu_l, hu_r, 0, 0, updates[0], updates[1], updates[2], updates[3], maxEdgeSpeed
    );
    REQUIRE_THAT(updates[0], Catch::Matchers::WithinAbs(0, tolerance));
    REQUIRE_THAT(updates[2], Catch::Matchers::WithinAbs(0, tolerance));
  }

  SECTION("supersonic problem (negative)"){
    RealType h_l = 20;
    RealType hu_l = h_l * (-50);
    RealType h_r = 25;
    RealType hu_r = h_r * (-45);
    RealType maxEdgeSpeed = 0;
    solver.computeNetUpdates(
      h_l, h_r, hu_l, hu_r, 0, 0, updates[0], updates[1], updates[2], updates[3], maxEdgeSpeed
    );
    REQUIRE_THAT(updates[1], Catch::Matchers::WithinAbs(0, tolerance));
    REQUIRE_THAT(updates[3], Catch::Matchers::WithinAbs(0, tolerance));
  }

  SECTION("different heights, no momentum") {
    RealType max_speed = 0;
    solver.computeNetUpdates(15, 10, 0, 0, 0, 0, updates[0], updates[1], updates[2], updates[3], max_speed);
    RealType eigenvalue_1 = -1 * sqrt(9.81*12.5);
    RealType eigenvalue_2 = -1 * eigenvalue_1;
    RealType a_1 = (-0.5 * 9.81 * (15*15 - 10*10)) / (2 * eigenvalue_2);
    RealType a_2 = a_1 * (-1);
    // Use error terms to check for interval, not for equality
    REQUIRE(updates[0] == a_2);
    REQUIRE(updates[1] == a_1);
    REQUIRE(updates[2] == a_2 * eigenvalue_1);
    REQUIRE(updates[3] == a_1 * eigenvalue_2);
  }
}