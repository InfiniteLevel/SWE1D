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

//This also tests f_derivative and complete_function_derivative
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

TEST_CASE("f function gives correct output") {
    SECTION("eta <= eta_LR works"){
        REQUIRE_THAT(exactSolverNewtonScheme::f<RealType>(4,10,2), Catch::Matchers::WithinAbs(-6.35571536, 0.001));
        REQUIRE_THAT(exactSolverNewtonScheme::f<RealType>(-3,15,10), Catch::Matchers::WithinAbs(-14.7474467, 0.001));
    }
    SECTION("eta > eta_LR works"){
        REQUIRE_THAT(exactSolverNewtonScheme::f<RealType>(9,-0.5,7), Catch::Matchers::WithinAbs(9.7862814228, 0.001));
        REQUIRE_THAT(exactSolverNewtonScheme::f<RealType>(15,5,2), Catch::Matchers::WithinAbs(9.946073, 0.001));
    }
}

TEST_CASE("complete function gives correct output"){
    RealType eta = GENERATE(0.1, 10, 3, 4);
    RealType eta_L = GENERATE(0.1, 10, 3, 4);
    RealType eta_R = GENERATE(0.1, 10, 3, 4);
    RealType v_L = GENERATE(0.1, 10, 3, 4);
    RealType v_R = GENERATE(0.1, 10, 3, 4);
    RealType h_0 = GENERATE(0.1, 10, 3, 4);
    RealType solution = exactSolverNewtonScheme::complete_function<RealType>(eta, eta_L, eta_R, v_L, v_R, h_0);
    RealType expected = exactSolverNewtonScheme::f<RealType>(eta, eta_L, h_0) + exactSolverNewtonScheme::f<RealType>(eta, eta_R, h_0) + v_R -v_L;
    REQUIRE_THAT(solution, Catch::Matchers::WithinAbs(expected, 0.01));
}