#include <algorithm>
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>
#include "Ippl.h"
#include "Utilities/TrackingTiming.h"
#include "gtest/gtest.h"

namespace {
    // Kernels live in free functions: nvcc rejects device lambdas in the private TestBody().
    template <class View>
    void fillIndices(View values) {
        Kokkos::parallel_for(
                "first phase", values.extent(0), KOKKOS_LAMBDA(size_t i) { values(i) = int(i); });
    }

    template <class View>
    void tripleValues(View values) {
        Kokkos::parallel_for(
                "second phase", values.extent(0), KOKKOS_LAMBDA(size_t i) { values(i) *= 3; });
    }
}  // namespace

class TrackingTimingTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
        ippl::Info->setOutputLevel(1);
    }
    static void TearDownTestSuite() {
        if (tracking_timing::enabled()) {
            IpplTimings::print(ippl::Comm->rank() == 0 ? "tracking-timing.dat" : "/dev/null");
            if (ippl::Comm->rank() == 0) {
                std::ifstream input("tracking-timing.dat");
                std::ostringstream text;
                text << input.rdbuf();
                for (const char* name : tracking_timing::names)
                    EXPECT_NE(text.str().find(name), std::string::npos) << name;
            }
        }
        ippl::finalize();
    }
};

TEST_F(TrackingTimingTest, DisabledModeDoesNotRegisterAndNamesAreUnique) {
    const auto before = IpplTimings::getTimerNames();
    tracking_timing::initialize();
    {
        tracking_timing::Region region(tracking_timing::Stage::Step);
        region.switchTo(tracking_timing::Stage::Control);
        region.stop();
        region.stop();
    }
    if (!tracking_timing::enabled()) EXPECT_EQ(before, IpplTimings::getTimerNames());
    std::set<std::string> names;
    for (const char* name : tracking_timing::names) {
        EXPECT_LE(std::string(name).size(), 20);
        EXPECT_TRUE(names.insert(name).second);
    }
}

TEST_F(TrackingTimingTest, AdjacentPhasesCompleteWorkAndExceptionsStopScopes) {
    using namespace tracking_timing;
    initialize();
    Kokkos::View<int*> values("tracking profile test", 1024);
    const auto before = enabled() ? IpplTimings::getMeasurements("Trk control").size() : 0;
    {
        Region parent(Stage::Step);
        Region phase(Stage::Control);
        fillIndices(values);
        phase.switchTo(Stage::Transport1);
        tripleValues(values);
        phase.stop();
        phase.stop();
    }
    EXPECT_THROW(
            timed(Stage::Reference,
                  [] {
                      throw std::runtime_error("expected");
                  }),
            std::runtime_error);
    if (enabled()) {
        EXPECT_EQ(IpplTimings::getMeasurements("Trk control").size(), before + 1);
        EXPECT_FALSE(IpplTimings::infoTimer("Trk reference")->running);
        EXPECT_FALSE(IpplTimings::infoTimer("Trk step")->running);
    }
    const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), values);
    for (size_t i = 0; i < values.extent(0); ++i)
        EXPECT_EQ(host(i), 3 * int(i));
}

TEST_F(TrackingTimingTest, ApertureContextAndInactiveScopesRestoreState) {
    using namespace tracking_timing;
    EXPECT_FALSE(inApertures);
    const auto before = enabled() ? IpplTimings::getMeasurements("Apt mark").size() : 0;
    {
        Region inactive(Stage::ApertureMark, false);
        ApertureContext outer;
        EXPECT_EQ(inApertures, enabled());
        {
            ApertureContext inner;
            EXPECT_EQ(inApertures, enabled());
        }
        EXPECT_EQ(inApertures, enabled());
    }
    EXPECT_FALSE(inApertures);
    if (enabled()) EXPECT_EQ(IpplTimings::getMeasurements("Apt mark").size(), before);
}

TEST_F(TrackingTimingTest, BatchHistogramSeparatesExecutionsFromMisses) {
    using namespace tracking_timing;
    batchCounts().clear();
    recordBatch(128, false);
    recordBatch(128, true);
    recordBatch(7, false);
    std::ostringstream out;
    printBatchCounts(out);
    if (enabled()) {
        EXPECT_EQ(batchCounts().at(128).calls, 2);
        EXPECT_EQ(batchCounts().at(128).misses, 1);
        EXPECT_NE(out.str().find("count=7 calls=1 plan_misses=1"), std::string::npos);
    } else {
        EXPECT_TRUE(batchCounts().empty());
        EXPECT_TRUE(out.str().empty());
    }
}
