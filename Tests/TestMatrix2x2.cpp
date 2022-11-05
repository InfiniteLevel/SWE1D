#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "Tools/RealType.hpp"
#include "Solvers/Matrix2x2.hpp"

TEST_CASE("Inversing two times gives original matrix", "[matrix, inverse]") {
  RealType tolerance = 0.0000001;
  RealType a = GENERATE(1, 2, 3);
  RealType b = GENERATE(0.33, 0.66, 0.99);
  RealType c = GENERATE(0.5, 1.5, 2.5);
  RealType d = GENERATE(0.2, 0.4, 0.6, 0.8);

  Matrix2x2<RealType> m{a, b, c, d};
  m.inverse();
  m.inverse();
  REQUIRE_THAT(a, Catch::Matchers::WithinAbs(m.get(0,0), tolerance));
  REQUIRE_THAT(b, Catch::Matchers::WithinAbs(m.get(0,1), tolerance));
  REQUIRE_THAT(c, Catch::Matchers::WithinAbs(m.get(1,0), tolerance));
  REQUIRE_THAT(d, Catch::Matchers::WithinAbs(m.get(1,1), tolerance));
}

TEST_CASE("Correct values for inverting matrix", "[matrix, inverse]") {
  RealType tolerance = 0.0000001;
  RealType a = 1;
  RealType b = 2;
  RealType c = 3;
  RealType d = 4;

  RealType expected_a = -2;
  RealType expected_b = 1;
  RealType expected_c = 1.5;
  RealType expected_d = -0.5;

  Matrix2x2<RealType> m{a, b, c, d};
  m.inverse();
  REQUIRE_THAT(m.get(0,0), Catch::Matchers::WithinAbs(expected_a, tolerance));
  REQUIRE_THAT(m.get(0,1), Catch::Matchers::WithinAbs(expected_b, tolerance));
  REQUIRE_THAT(m.get(1,0), Catch::Matchers::WithinAbs(expected_c, tolerance));
  REQUIRE_THAT(m.get(1,1), Catch::Matchers::WithinAbs(expected_d, tolerance));

  Matrix2x2<RealType> m_2{d, c, b, a};
  m_2.inverse();
  REQUIRE_THAT(m_2.get(0,0), Catch::Matchers::WithinAbs(expected_d, tolerance));
  REQUIRE_THAT(m_2.get(0,1), Catch::Matchers::WithinAbs(expected_c, tolerance));
  REQUIRE_THAT(m_2.get(1,0), Catch::Matchers::WithinAbs(expected_b, tolerance));
  REQUIRE_THAT(m_2.get(1,1), Catch::Matchers::WithinAbs(expected_a, tolerance));
}

TEST_CASE("Vector multiplication with (1,1) vector", "[matrix, vector]") {
  RealType tolerance = 0.0000001;
  RealType a = GENERATE(1, 2, 3);
  RealType b = GENERATE(0.33, 0.66, 0.99);
  RealType c = GENERATE(0.5, 1.5, 2.5);
  RealType d = GENERATE(0.2, 0.4, 0.6, 0.8);

  Matrix2x2<RealType> m{a, b, c, d};
  Vec2<RealType> v{1, 1};
  Vec2<RealType> sol = m*v;

  RealType expected_first = a + b;
  RealType expected_second = c + d;

  REQUIRE_THAT(sol.first, Catch::Matchers::WithinAbs(expected_first, tolerance));
  REQUIRE_THAT(sol.second, Catch::Matchers::WithinAbs(expected_second, tolerance));
}

TEST_CASE("Vector multiplication with general vector", "[matrix, vector]") {
  RealType tolerance = 0.0000001;
  RealType a = GENERATE(1, 2, 3);
  RealType b = GENERATE(0.33, 0.66, 0.99);
  RealType c = GENERATE(0.5, 1.5, 2.5);
  RealType d = GENERATE(0.2, 0.4, 0.6, 0.8);

  RealType v_a = GENERATE(0, 0.5, 3);
  RealType v_b = GENERATE(0, 2.7, 5.5);

  Matrix2x2<RealType> m{a, b, c, d};
  Vec2<RealType> v{v_a, v_b};
  Vec2<RealType> sol = m*v;

  RealType expected_first = a * v_a + b * v_b;
  RealType expected_second = c * v_a + d * v_b;

  REQUIRE_THAT(sol.first, Catch::Matchers::WithinAbs(expected_first, tolerance));
  REQUIRE_THAT(sol.second, Catch::Matchers::WithinAbs(expected_second, tolerance));
}