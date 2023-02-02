#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include "Tools/RealType.hpp"
#include "Blocks/SurfaceGradientBlock.hpp"


TEST_CASE("VanLeer-Limiter of the sgm method"){
    RealType left_value{2};
    RealType right_value{-1};
    RealType result;
    result = Blocks::SurfaceGradientBlock::vanLeerLimiter(left_value, right_value);

    REQUIRE_THAT(result, Catch::Matchers::WithinAbs(0, 0.001));
}

TEST_CASE("Minmod-Limiter of the sgm method"){
    RealType left_value{2};
    RealType right_value{-1};
    RealType result;
    result = Blocks::SurfaceGradientBlock::minmodLimiter(left_value, right_value);

    REQUIRE_THAT(result, Catch::Matchers::WithinAbs(0, 0.001));
}

TEST_CASE("Superbee of the sgm method"){
    RealType left_value{2};
    RealType right_value{-1};
    RealType result;
    result = Blocks::SurfaceGradientBlock::superbeeLimiter(left_value, right_value);

    REQUIRE_THAT(result, Catch::Matchers::WithinAbs(0., 0.001));
}