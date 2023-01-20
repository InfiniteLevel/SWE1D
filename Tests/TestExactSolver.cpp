#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "Tools/RealType.hpp"
#include "Solvers/HelperFunctions.hpp"
#include "Solvers/ExactSolver.hpp"

TEST_CASE("Newton Solver calculates approximate value"){
    REQUIRE_THAT(exactRiemannSolve::newton_solve<RealType>(10, 15, 5, 20, 8, 0.5), Catch::Matchers::WithinAbs(0/*Hier den Lösungswert einsetzen*/, 0.5));
}