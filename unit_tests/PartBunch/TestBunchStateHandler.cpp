#include <gtest/gtest.h>

#include "Ippl.h"
#include "PartBunch/BunchStateHandler.h"

class BunchStateHandlerTest : public ::testing::Test {
protected:
    static void SetUpTestSuite() {
        int argc    = 0;
        char** argv = nullptr;
        ippl::initialize(argc, argv);
    }

    static void TearDownTestSuite() { ippl::finalize(); }
};

TEST_F(BunchStateHandlerTest, RegisterContainerReturnsFreshSlot) {
    BunchStateHandler h;
    auto s = h.registerContainer();
    ASSERT_TRUE(s);
    EXPECT_FALSE(s->unitlessPositions);
}

TEST_F(BunchStateHandlerTest, UnitlessPositionsToggle) {
    BunchStateHandler h;
    auto s = h.registerContainer();

    s->setUnitlessPositions(true);
    EXPECT_TRUE(s->unitlessPositions);
    s->setUnitlessPositions(false);
    EXPECT_FALSE(s->unitlessPositions);
}

TEST_F(BunchStateHandlerTest, PerContainerSlotsAreIndependent) {
    BunchStateHandler h;
    auto a = h.registerContainer();
    auto b = h.registerContainer();
    ASSERT_NE(a.get(), b.get());

    // Switching only `a` must not affect `b`.
    a->setUnitlessPositions(true);
    EXPECT_TRUE(a->unitlessPositions);
    EXPECT_FALSE(b->unitlessPositions);

    // And vice-versa.
    a->setUnitlessPositions(false);
    b->setUnitlessPositions(true);
    EXPECT_FALSE(a->unitlessPositions);
    EXPECT_TRUE(b->unitlessPositions);
}

TEST_F(BunchStateHandlerTest, SlotLifetimeFollowsCallerOwnership) {
    BunchStateHandler h;

    // Keep a weak_ptr to observe when the slot dies.
    std::weak_ptr<BunchStateHandler::ContainerState> observer;
    {
        auto s   = h.registerContainer();
        observer = s;
        EXPECT_FALSE(observer.expired());
    }
    // Last strong ref released: slot is destroyed, handler's weak_ptr expires.
    EXPECT_TRUE(observer.expired());
}

// -----------------------------------------------------------------------------
// Aggressive-sync tests: require >1 MPI rank to actually exercise divergence.
// With a single rank the allreduce is a no-op and proves nothing, so skip.
// -----------------------------------------------------------------------------

TEST_F(BunchStateHandlerTest, AggressiveSync_UnitlessPositionsConverge) {
    if (ippl::Comm->size() < 2) {
        GTEST_SKIP() << "Requires at least 2 MPI ranks to exercise divergent setter calls.";
    }

    BunchStateHandler h(true);
    auto s = h.registerContainer();
    EXPECT_FALSE(s->unitlessPositions);

    // Only last rank flips to unitless; all ranks should converge to true.
    const bool isLast = (ippl::Comm->rank() == ippl::Comm->size() - 1);
    s->setUnitlessPositions(isLast);
    EXPECT_TRUE(s->unitlessPositions);
}

TEST_F(BunchStateHandlerTest, AggressiveSync_OffDoesNotSynchronize) {
    if (ippl::Comm->size() < 2) {
        GTEST_SKIP() << "Requires at least 2 MPI ranks to distinguish synced from unsynced.";
    }

    BunchStateHandler h(false);
    auto s = h.registerContainer();

    // Only rank 0 switches; with sync off, other ranks keep physical positions.
    const bool isFirst = ippl::Comm->rank() == 0;
    s->setUnitlessPositions(isFirst);
    EXPECT_EQ(s->unitlessPositions, isFirst);
}
