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

// MEMORY BETWEEN TEST CASES (ABT #1687). The geometry cases allocate gigabytes (a faceted weld, a STEP round trip) and
// free them, but glibc keeps what was freed in its arenas, so one process running many cases ratcheted up to its
// largest cases' sum: [realwinding]~[battery]~[slow], 87 cases, ended at 10.5 GB resident. After each case the freed
// heap is handed back to the system (malloc_trim), as Mesh3d does between its phases; the same 87 cases then end at
// 0.2 GB, so nothing is retained by the code. MVB_TEST_RSS=1 prints the resident set before and after, per case.
#include <catch2/catch_test_case_info.hpp>
#include <catch2/reporters/catch_reporter_event_listener.hpp>
#include <catch2/reporters/catch_reporter_registrars.hpp>
#include <cstdio>
#include <cstdlib>
#include <unistd.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif
namespace {
double residentMb() {
    std::FILE* f = std::fopen("/proc/self/statm", "r");
    if (!f) return 0.0;
    long pagesTotal = 0, pagesResident = 0;
    if (std::fscanf(f, "%ld %ld", &pagesTotal, &pagesResident) != 2) pagesResident = 0;
    std::fclose(f);
    return static_cast<double>(pagesResident) * static_cast<double>(sysconf(_SC_PAGESIZE)) / 1048576.0;
}
class ReturnFreedHeap : public Catch::EventListenerBase {
public:
    using Catch::EventListenerBase::EventListenerBase;
    void testCaseEnded(const Catch::TestCaseStats& stats) override {
        const bool report = std::getenv("MVB_TEST_RSS") != nullptr;
        const double held = report ? residentMb() : 0.0;
#ifdef __GLIBC__
        malloc_trim(0);
#endif
        if (report)
            std::fprintf(stderr, "[rss] %8.0f MB -> %8.0f MB once the freed heap is returned : %s\n", held, residentMb(),
                         stats.testInfo->name.c_str());
    }
};
}   // namespace
CATCH_REGISTER_LISTENER(ReturnFreedHeap)
