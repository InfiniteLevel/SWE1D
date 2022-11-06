#include "Solvers/FWaveSolver.hpp"
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <memory>
#include "Tools/RealType.hpp"
#include "Blocks/WavePropagationBlock.hpp"
#include <iostream>


RealType tolerance = 0.0000001;


TEST_CASE("Correct calculations of F-Wave updates", "[fwave]") {
  std::unique_ptr<RealType[]> updates(new RealType[4]);
  Solvers::FWaveSolver<RealType> solver;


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

  SECTION("middle states"){
    RealType tolerance_analytical = 0.01;
    // size is 2
    // Allocate memory
    // Water height
    RealType* h = new RealType[2 + 2];
    // Momentum
    RealType* hu = new RealType[2 + 2];
    {
    h[0] = 8899.326826472694; //h_l
    h[1] = 8899.326826472694; //h_l
    h[2] = 8899.326826472694; //h_r
    h[3] = 8899.326826472694; //h_r
    hu[0] = 122.0337839252433; //hu_l
    hu[1] = 122.0337839252433; //hu_l
    hu[2] = -122.0337839252433; //hu_r
    hu[3] = -122.0337839252433; //hu_r
    
    Blocks::WavePropagationBlock wavePropagation(h, hu, 2, RealType(1000) / 2);
    
    // Current time of simulation
    double t = 0;

    // number of timesteps is 100
    for (unsigned int i = 0; i < 100; i++) {
      // Do one time step

      // Update boundaries
      wavePropagation.setOutflowBoundaryConditions();

      // Compute numerical flux on each edge
      RealType maxTimeStep = wavePropagation.computeNumericalFluxes();

      // Update unknowns from net updates
      wavePropagation.updateUnknowns(maxTimeStep);

      // Update time
      t += maxTimeStep;
    }
    REQUIRE_THAT(h[1], Catch::Matchers::WithinAbs(8899.739847378269, tolerance_analytical));
    REQUIRE_THAT(h[2], Catch::Matchers::WithinAbs(8899.739847378269, tolerance_analytical));
    }

    {
    h[0] = 4835.4747407572; //h_l
    h[1] = 4835.4747407572; //h_l
    h[2] = 4835.4747407572; //h_r
    h[3] = 4835.4747407572; //h_r
    hu[0] = -316.7316682854589; //hu_l
    hu[1] = -316.7316682854589; //hu_l
    hu[2] = 316.7316682854589; //hu_r
    hu[3] = 316.7316682854589; //hu_r
    
    Blocks::WavePropagationBlock wavePropagation(h, hu, 2, RealType(1000) / 2);
    
    // Current time of simulation
    double t = 0;

    // number of timesteps is 100
    for (unsigned int i = 0; i < 100; i++) {
      // Do one time step

      // Update boundaries
      wavePropagation.setOutflowBoundaryConditions();

      // Compute numerical flux on each edge
      RealType maxTimeStep = wavePropagation.computeNumericalFluxes();

      // Update unknowns from net updates
      wavePropagation.updateUnknowns(maxTimeStep);

      // Update time
      t += maxTimeStep;
    }

    REQUIRE_THAT(h[1], Catch::Matchers::WithinAbs(4834.020605612588, tolerance_analytical));
    REQUIRE_THAT(h[2], Catch::Matchers::WithinAbs(4834.020605612588, tolerance_analytical));
    }
    {
    h[0] = 2669.213732961731; //h_l
    h[1] = 2669.213732961731; //h_l
    h[2] = 2648.218075328492; //h_r
    h[3] = 2648.218075328492; //h_r
    hu[0] = 204.1349287124372; //hu_l
    hu[1] = 204.1349287124372; //hu_l
    hu[2] = 76.41611510064827; //hu_r
    hu[3] = 76.41611510064827; //hu_r
    
    Blocks::WavePropagationBlock wavePropagation(h, hu, 2, RealType(1000) / 2);
    
    // Current time of simulation
    double t = 0;

    // number of timesteps is 100
    for (unsigned int i = 0; i < 100; i++) {
      // Do one time step

      // Update boundaries
      wavePropagation.setOutflowBoundaryConditions();

      // Compute numerical flux on each edge
      RealType maxTimeStep = wavePropagation.computeNumericalFluxes();

      // Update unknowns from net updates
      wavePropagation.updateUnknowns(maxTimeStep);

      // Update time
      t += maxTimeStep;
    }

    REQUIRE_THAT(h[1], Catch::Matchers::WithinAbs(2659.097539351504, tolerance_analytical));
    REQUIRE_THAT(h[2], Catch::Matchers::WithinAbs(2659.097539351504, tolerance_analytical));
    }

    {

    h[0] = 5202.661864897775; //h_l
    h[1] = 5202.661864897775; //h_l
    h[2] = 5202.661864897775; //h_r
    h[3] = 5202.661864897775; //h_r
    hu[0] = -419.6514337089392; //hu_l
    hu[1] = -419.6514337089392; //hu_l
    hu[2] = 419.6514337089392; //hu_r
    hu[3] = 419.6514337089392; //hu_r
    
    Blocks::WavePropagationBlock wavePropagation(h, hu, 2, RealType(1000) / 2);
    
    // Current time of simulation
    double t = 0;

    // number of timesteps is 100
    for (unsigned int i = 0; i < 100; i++) {
      // Do one time step

      // Update boundaries
      wavePropagation.setOutflowBoundaryConditions();

      // Compute numerical flux on each edge
      RealType maxTimeStep = wavePropagation.computeNumericalFluxes();

      // Update unknowns from net updates
      wavePropagation.updateUnknowns(maxTimeStep);

      // Update time
      t += maxTimeStep;
    }

    REQUIRE_THAT(h[1], Catch::Matchers::WithinAbs(5200.804476876656, tolerance_analytical));
    REQUIRE_THAT(h[2], Catch::Matchers::WithinAbs(5200.804476876656, tolerance_analytical));
    }

    {
				

    h[0] = 10665.48360035474; //h_l
    h[1] = 10665.48360035474; //h_l
    h[2] = 10665.48360035474; //h_r
    h[3] = 10665.48360035474; //h_r
    hu[0] = 834.601076457942; //hu_l
    hu[1] = 834.601076457942; //hu_l
    hu[2] = -834.601076457942; //hu_r
    hu[3] = -834.601076457942; //hu_r
    
    Blocks::WavePropagationBlock wavePropagation(h, hu, 2, RealType(1000) / 2);
    
    // Current time of simulation
    double t = 0;

    // number of timesteps is 100
    for (unsigned int i = 0; i < 100; i++) {
      // Do one time step

      // Update boundaries
      wavePropagation.setOutflowBoundaryConditions();

      // Compute numerical flux on each edge
      RealType maxTimeStep = wavePropagation.computeNumericalFluxes();

      // Update unknowns from net updates
      wavePropagation.updateUnknowns(maxTimeStep);

      // Update time
      t += maxTimeStep;
    }

    REQUIRE_THAT(h[1], Catch::Matchers::WithinAbs(10668.06396108438, tolerance_analytical));
    REQUIRE_THAT(h[2], Catch::Matchers::WithinAbs(10668.06396108438, tolerance_analytical));
    }

    // Free allocated memory
    delete[] h;
    delete[] hu;
  }
	

  
}