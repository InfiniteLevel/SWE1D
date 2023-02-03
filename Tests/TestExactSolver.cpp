#include <iostream>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include "Solvers/NewtonSolver.hpp"
#include "Solvers/ExactSolver.hpp"
#include "Tools/RealType.hpp"

TEST_CASE("Newton Solver calculates approximate value"){
    REQUIRE_THAT(
    exactSolverNewtonScheme::newton_solve<RealType>(10, 15, 5, 20, 8, 0.1), Catch::Matchers::WithinAbs(2.9, 0.1));
}

TEST_CASE("Computed eta leads to correct output for complete function") {
    RealType eta_l = GENERATE(0.2, 5, 12, 5);
    RealType eta_r = GENERATE(-0.1, 6, 1);
    RealType u_l = GENERATE(4,5,7,8);
    RealType u_r = GENERATE(0.1, 0.2, 0.333, 0.5);
    RealType h0 = GENERATE(2,6,3);

    RealType eta_star = exactSolverNewtonScheme::newton_solve<RealType>(eta_l, eta_r, u_l, u_r, h0, 0.001);
    RealType function_result = exactSolverNewtonScheme::complete_function(eta_star,eta_l, eta_r, u_l, u_r, h0);
    REQUIRE_THAT(function_result, Catch::Matchers::WithinAbs(0, 0.001));
}