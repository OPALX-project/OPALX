//
// Copyright (c) 2026, Paul Scherrer Institute, Villigen PSI, Switzerland
// All rights reserved
//
// This file is part of OPALX.
//
// OPALX is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// You should have received a copy of the GNU General Public License
// along with OPALX. If not, see <https://www.gnu.org/licenses/>.
//
#include <mpi.h>

#include "Ippl.h"

#include "AbsBeamline/ElementBase.h"
#include "Attributes/Attributes.h"
#include "Elements/OpalElement.h"
#include "Elements/OpalRBend.h"
#include "Elements/OpalSBend.h"
#include "Utilities/OpalException.h"
#include "ValueDefinitions/RealVariable.h"
#include "gtest/gtest.h"

#include <memory>
#include <optional>
#include <string>
#include <vector>
#include "../KeywordObjects.h"

// The transverse aperture of a bend is bounded vertically by the pole gap (HGAP) and
// horizontally by HAPERT or by APERTURE. HAPERT and APERTURE are mutually exclusive, and
// HAPERT needs a positive HGAP. A hard-edge bend (HGAP = 0) takes an explicit APERTURE as
// given.

namespace {

    enum class BendKind { SBend, RBend };

    /// What the input writes. An unset field is left at its attribute default, which the
    /// build tells apart through Attribute::defaultUsed().
    struct BendSpec {
        std::optional<double> hgap;
        std::optional<double> hapert;
        std::optional<std::string> aperture;
    };

    /// The runtime element a RUN builds for a bend with @p spec.
    std::shared_ptr<ElementBase> makeBend(BendKind kind, const BendSpec& spec) {
        std::unique_ptr<OpalElement> bend;
        if (kind == BendKind::SBend) {
            bend = opalx::test::makeKeywordObject<OpalSBend>("SBEND", "SBEND");
        } else {
            bend = opalx::test::makeKeywordObject<OpalRBend>("RBEND", "RBEND");
        }

        Attributes::setReal(*bend->findAttribute("L"), 1.0);
        Attributes::setReal(*bend->findAttribute("ELEMEDGE"), 0.0);
        if (spec.hgap.has_value()) {
            Attributes::setReal(*bend->findAttribute("HGAP"), spec.hgap.value());
        }
        if (spec.hapert.has_value()) {
            Attributes::setReal(*bend->findAttribute("HAPERT"), spec.hapert.value());
        }
        if (spec.aperture.has_value()) {
            Attributes::setString(*bend->findAttribute("APERTURE"), spec.aperture.value());
        }
        return opalx::test::buildFrom(*bend);
    }

    void expectAperture(
            const std::shared_ptr<ElementBase>& bend, ApertureType type,
            const std::vector<double>& args) {
        ElementBase* element = bend.get();
        ASSERT_NE(element, nullptr);
        const auto aperture = element->getAperture();
        EXPECT_EQ(aperture.first, type);
        ASSERT_EQ(aperture.second.size(), args.size());
        for (size_t i = 0; i < args.size(); ++i) {
            EXPECT_DOUBLE_EQ(aperture.second[i], args[i]) << "aperture arg " << i;
        }
    }

    class TestOpalBend : public testing::TestWithParam<BendKind> {
    protected:
        // The bends allocate Kokkos views for their multipole coefficients, so the runtime
        // has to be up before the first bend is built.
        static void SetUpTestSuite() {
            int argc    = 0;
            char** argv = nullptr;
            ippl::initialize(argc, argv);
        }

        static void TearDownTestSuite() { ippl::finalize(); }

        void SetUp() override {
            // Both bends read OpalData::getP0() when scaling their multipole coefficients.
            // In a full run the RealVariable exemplar creates and registers the P0 variable;
            // without it getP0() dereferences a null pointer. Created once for the suite and
            // intentionally never deleted, since OpalData keeps referring to it.
            opalx::test::keyword<RealVariable>("REAL_VARIABLE");
        }
    };

}  // namespace

TEST_P(TestOpalBend, NoApertureAttributesKeepsTheDefault) {
    expectAperture(makeBend(GetParam(), {}), ApertureType::ELLIPTICAL, {1e6, 1e6});
}

TEST_P(TestOpalBend, HgapAloneInstallsTheVerticalWall) {
    // The poles are the vertical limit even when the deck asks for nothing else; the
    // horizontal half-width stays at the "no limit" default.
    BendSpec spec;
    spec.hgap = 0.02;
    expectAperture(makeBend(GetParam(), spec), ApertureType::RECTANGULAR, {1e6, 0.02});
}

TEST_P(TestOpalBend, HapertSetsTheHorizontalHalfWidthOnly) {
    BendSpec spec;
    spec.hgap   = 0.02;
    spec.hapert = 0.15;
    // Not {0.15, 0.15}: HAPERT is the bend-plane half-aperture, not a square.
    expectAperture(makeBend(GetParam(), spec), ApertureType::RECTANGULAR, {0.15, 0.02});
}

TEST_P(TestOpalBend, HapertIsAHalfWidthWhileApertureTakesFullWidths) {
    BendSpec fromHapert;
    fromHapert.hgap   = 0.02;
    fromHapert.hapert = 0.15;

    BendSpec fromAperture;
    fromAperture.hgap     = 0.02;
    fromAperture.aperture = "RECTANGLE(0.3,0.04)";

    // 0.15 written as HAPERT is the same wall as 0.3 written as an APERTURE full width.
    expectAperture(makeBend(GetParam(), fromHapert), ApertureType::RECTANGULAR, {0.15, 0.02});
    expectAperture(makeBend(GetParam(), fromAperture), ApertureType::RECTANGULAR, {0.15, 0.02});
}

TEST_P(TestOpalBend, ApertureKeepsItsOwnShape) {
    BendSpec spec;
    spec.hgap     = 0.02;
    spec.aperture = "ELLIPSE(0.3,0.03)";
    expectAperture(makeBend(GetParam(), spec), ApertureType::ELLIPTICAL, {0.15, 0.015});
}

TEST_P(TestOpalBend, ApertureFlushWithThePoleFacesIsAccepted) {
    // Vertical half-aperture exactly HGAP: a chamber flush with the poles is legal.
    BendSpec spec;
    spec.hgap     = 0.02;
    spec.aperture = "RECTANGLE(0.3,0.04)";
    EXPECT_NO_THROW(makeBend(GetParam(), spec));
}

TEST_P(TestOpalBend, ApertureTallerThanTheGapThrows) {
    BendSpec spec;
    spec.hgap     = 0.02;
    spec.aperture = "RECTANGLE(0.3,0.05)";  // vertical half-width 0.025 > HGAP
    EXPECT_THROW(makeBend(GetParam(), spec), OpalException);
}

TEST_P(TestOpalBend, ApertureAndHapertTogetherThrow) {
    BendSpec spec;
    spec.hgap     = 0.02;
    spec.hapert   = 0.15;
    spec.aperture = "RECTANGLE(0.3,0.04)";
    EXPECT_THROW(makeBend(GetParam(), spec), OpalException);
}

TEST_P(TestOpalBend, HapertWithoutAPositiveHgapThrows) {
    BendSpec hapertNoHgap;
    hapertNoHgap.hapert = 0.15;
    EXPECT_THROW(makeBend(GetParam(), hapertNoHgap), OpalException);

    BendSpec hapertZeroHgap;
    hapertZeroHgap.hgap   = 0.0;
    hapertZeroHgap.hapert = 0.15;
    EXPECT_THROW(makeBend(GetParam(), hapertZeroHgap), OpalException);
}

TEST_P(TestOpalBend, HardEdgeTakesAnExplicitApertureAsGiven) {
    // No pole gap to compare with: the vertical half-width may be anything.
    BendSpec apertureNoHgap;
    apertureNoHgap.aperture = "RECTANGLE(0.3,0.04)";
    expectAperture(makeBend(GetParam(), apertureNoHgap), ApertureType::RECTANGULAR, {.15, .02});

    BendSpec apertureZeroHgap;
    apertureZeroHgap.hgap     = 0.0;
    apertureZeroHgap.aperture = "ELLIPSE(0.3,0.5)";
    expectAperture(makeBend(GetParam(), apertureZeroHgap), ApertureType::ELLIPTICAL, {.15, .25});
}

TEST_P(TestOpalBend, NegativeHgapThrows) {
    BendSpec spec;
    spec.hgap = -0.01;
    EXPECT_THROW(makeBend(GetParam(), spec), OpalException);
}

TEST_P(TestOpalBend, ExplicitZeroHapertThrows) {
    // A zero half-aperture would put every particle outside the element.
    BendSpec spec;
    spec.hgap   = 0.02;
    spec.hapert = 0.0;
    EXPECT_THROW(makeBend(GetParam(), spec), OpalException);
}

TEST_P(TestOpalBend, HardEdgeWithoutScrapingStillWorks) {
    // HGAP = 0 means "no fringe modelled"; on its own it leaves the bend unrestricted.
    BendSpec spec;
    spec.hgap = 0.0;
    expectAperture(makeBend(GetParam(), spec), ApertureType::ELLIPTICAL, {1e6, 1e6});
}

INSTANTIATE_TEST_SUITE_P(
        Bends, TestOpalBend, testing::Values(BendKind::SBend, BendKind::RBend),
        [](const testing::TestParamInfo<BendKind>& info) {
            return info.param == BendKind::SBend ? "SBEND" : "RBEND";
        });
