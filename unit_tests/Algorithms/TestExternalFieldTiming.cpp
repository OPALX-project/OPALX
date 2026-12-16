#include <algorithm>
#include <fstream>
#include <sstream>
#include "Ippl.h"
#include "Utilities/ExternalFieldTiming.h"
#include "gtest/gtest.h"

namespace {
    // Kernels live in free functions: nvcc rejects device lambdas in the private TestBody().
    template <class View>
    void fillIndices(View values) {
        Kokkos::parallel_for(
                "timed work", values.extent(0),
                KOKKOS_LAMBDA(size_t i) { values(i) = static_cast<int>(i); });
    }
}  // namespace

class ExternalFieldTimingTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
        ippl::Info->setOutputLevel(1);
    }
    static void TearDownTestSuite() {
        if (external_field_timing::enabled()) {
            IpplTimings::print(ippl::Comm->rank() == 0 ? "external-field-timing.dat" : "/dev/null");
            if (ippl::Comm->rank() == 0) {
                std::ifstream file("external-field-timing.dat");
                std::ostringstream text;
                text << file.rdbuf();
                for (const char* name : external_field_timing::names)
                    EXPECT_NE(text.str().find(name), std::string::npos) << name;
            }
        }
        ippl::finalize();
    }
};

TEST_F(ExternalFieldTimingTest, InactiveTraversalDoesNotRegisterOrRunTimers) {
    const auto before = IpplTimings::getTimerNames();
    {
        const external_field_timing::Region timer(external_field_timing::Stage::Bounds);
        EXPECT_FALSE(external_field_timing::inExternalFields);
    }
    EXPECT_EQ(IpplTimings::getTimerNames(), before);
}

TEST_F(ExternalFieldTimingTest, NestedContextRestoresStateAndCompletedWorkIsRecordedOnce) {
    using namespace external_field_timing;
    EXPECT_FALSE(inExternalFields);
    Kokkos::View<int*> values("external-field timing test", 1024);
    {
        const Context context;
        EXPECT_EQ(inExternalFields, enabled());
        {
            const Context nested;
            EXPECT_EQ(inExternalFields, enabled());
        }
        EXPECT_EQ(inExternalFields, enabled());
        if (enabled()) {
            const auto registered = IpplTimings::getTimerNames();
            for (const char* name : names)
                EXPECT_NE(std::find(registered.begin(), registered.end(), name), registered.end());
        }
        const size_t before = enabled() ? IpplTimings::getMeasurements("Ext bounds").size() : 0;
        {
            Region timer(Stage::Bounds);
            fillIndices(values);
            timer.stop();
            timer.stop();
        }
        if (enabled()) {
            EXPECT_EQ(IpplTimings::getMeasurements("Ext bounds").size(), before + 1);
            EXPECT_FALSE(IpplTimings::infoTimer("Ext bounds")->running);
        }
    }
    EXPECT_FALSE(inExternalFields);
    const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), values);
    for (size_t i = 0; i < values.extent(0); ++i)
        EXPECT_EQ(host(i), i);
}
