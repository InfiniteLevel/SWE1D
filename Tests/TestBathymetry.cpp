#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "Tools/RealType.hpp"
#include "Solvers/HelperFunctions.hpp"
#include "Solvers/FWaveSolver.hpp"


RealType tolerance = 0.0000000001;

TEST_CASE("Same bathymetry on both sides has no effect on flux", "[bathymetry, flux]") {
  RealType h_l = GENERATE(0.01, 1.4, 5.2);
  RealType h_r = GENERATE(1, 3, 1092);
  RealType b = GENERATE(0.1, 0.6, 0.1298489, 6.21);

  Vec2<RealType> sol = Flux::bathymetryTerm(b, b, h_l, h_r);

  REQUIRE_THAT(sol.first, Catch::Matchers::WithinAbs(0.0, tolerance));
  REQUIRE_THAT(sol.second, Catch::Matchers::WithinAbs(0.0, tolerance));
}

TEST_CASE("Same bathymetry on both sides has no effect on fWaveSolver", "[bathymetry, fwave]") {
  RealType max_speed = 0;
  Solvers::FWaveSolver<RealType> solver;
  std::unique_ptr<RealType[]> updates_bathymetry(new RealType[4]);
  std::unique_ptr<RealType[]> updates_no_b(new RealType[4]);

  RealType h_l = GENERATE(0.01, 1.4, 5.2);
  RealType h_r = GENERATE(1, 3, 1092);
  RealType hu_l = GENERATE(0, 1.1, 2.2, 3.3);
  RealType hu_r = GENERATE(2, 4, 6, 8);
  RealType b = GENERATE(0.1, 0.6, 0.1298489, 6.21);

  solver.computeNetUpdates(h_l, h_r, hu_l, hu_r, 0, 0, updates_no_b[0], updates_no_b[1], updates_no_b[2], updates_no_b[3], max_speed);
  solver.computeNetUpdates(h_l, h_r, hu_l, hu_r, b, b, updates_bathymetry[0], updates_bathymetry[1], updates_bathymetry[2], updates_bathymetry[3], max_speed);

  for (size_t i=0; i<4; i++) {
    REQUIRE_THAT(updates_no_b[i], Catch::Matchers::WithinAbs(updates_bathymetry[i], tolerance));
  }
}

TEST_CASE("Correct effect of bathymetry on flux function with specific examples", "[bathymetry, flux]") {
  SECTION("h_l = 1, h_r = 3") {
    RealType h_l = 1;
    RealType h_r = 3;
    RealType b_l = GENERATE(1.5, 0.01, 12, 436.21, 0.0);
    RealType b_r = 2.5 + b_l;

    Vec2<RealType> sol = Flux::bathymetryTerm(b_l, b_r, h_l, h_r);
    RealType expected_second = -49.05;

    REQUIRE_THAT(sol.second, Catch::Matchers::WithinAbs(expected_second, tolerance));
  }
  SECTION("h_l = 10, h_r = 10") {
    RealType h = 10;
    RealType b_l = GENERATE(1.5, 0.01, 12, 436.21, 0.0);
    RealType b_r = 1 + b_l;

    Vec2<RealType> sol = Flux::bathymetryTerm(b_l, b_r, h, h);
    RealType expected_second = -98.1;

    REQUIRE_THAT(sol.second, Catch::Matchers::WithinAbs(expected_second, tolerance));
  }

}