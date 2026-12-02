#include <catch2/catch_test_macros.hpp>

#include "mvb/ConductorBuilder.h"

// THE TESTS RUN EVERY JUDGING PASS (ABT #2695). The library's default is none (mvb::Checks::Off): a drawing made for
// someone is not judged. Judging is what this binary is for, so every builder in it starts at Checks::All.
static const bool allChecksOn = (mvb::setDefaultChecks(mvb::Checks::All), true);

TEST_CASE("Skeleton compiles", "[sanity]") {
    REQUIRE(true);
}

TEST_CASE("The test binary runs every judging pass", "[sanity][abt2695]") {
    REQUIRE(allChecksOn);
    CHECK(mvb::defaultChecks() == mvb::Checks::All);
}
