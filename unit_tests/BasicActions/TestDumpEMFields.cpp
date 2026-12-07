//
// Class DumpEMFields
//   DumpEMFields dumps the dynamically changing fields of the lattice on a
//   user-defined Cartesian grid.
//
// Copyright (c) 2017, Chris Rogers
// All rights reserved
//
// This file is part of OPAL.
//
// OPAL is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// You should have received a copy of the GNU General Public License
// along with OPAL. If not, see <https://www.gnu.org/licenses/>.
//
#include "../TemporaryDirectory.h"

#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <vector>
#include "AbsBeamline/ElementBase.h"
#include "AbstractObjects/OpalData.h"
#include "Attributes/Attributes.h"
#include "BasicActions/DumpEMFields.h"
#include "Physics/Units.h"
#include "Structure/EMFieldDumpWriter.h"

#include "../KeywordObjects.h"
#include "BeamlineGeometry/Geometry.h"
#include "Elements/OpalBeamline.h"
#include "Utilities/OpalException.h"
#include "Utilities/Util.h"
#include "gtest/gtest.h"

namespace {

    /** Mockup for an Opal Component (e.g. field object). The idea is to test
     *  field lookup routines and placement routines and the like by generating a
     *  "fake" component.
     */
    class MockComponent : public ElementBase {
    public:
        /// @param yMax Upper end of the box in y; the box is -0.01 <= x, z <= 1, -1 <= y <= yMax.
        explicit MockComponent(double yMax = 0.) : ElementBase("MockComponent"), yMax_m(yMax) {
            getGeometry() = Geometry::makeNull();
        }
        ~MockComponent() override = default;
        void apply(const std::shared_ptr<ParticleContainer_t>& /*pc*/, const StepTime& /*time*/)
                override {}
        void applyOnHost(
                const Vector_t<double, 3>& r, double /*t*/, Vector_t<double, 3>& E,
                Vector_t<double, 3>& B) override {
            if (r(0) < -0.01 || r(0) > 1. || r(1) < -1. || r(1) > yMax_m || r(2) < -0.01
                || r(2) > 1.) {
                return;  // out of bounds: no field
            }
            B(0) = r(0);
            B(1) = r(1);
            B(2) = r(2);
            E(0) = -r(0);
            E(1) = -r(1);
            E(2) = -r(2);
        }
        void initialise(PartBunch_t*) override {}
        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = 1.0;
        }

    private:
        /// Upper end of the box in y.
        double yMax_m;
    };

    void setOneAttribute(DumpEMFields* dump, const std::string& name, const double value) {
        Attributes::setReal(*dump->findAttribute(name), value);
    }

    void setAttributesCart(
            DumpEMFields* dump, const double x0, const double dx, const double nx, const double y0,
            const double dy, const double ny, const double z0, const double dz, const double nz,
            const double t0, const double dt, const double nt, const std::string& filename) {
        setOneAttribute(dump, "X_START", x0);
        setOneAttribute(dump, "DX", dx);
        setOneAttribute(dump, "X_STEPS", nx);
        setOneAttribute(dump, "Y_START", y0);
        setOneAttribute(dump, "DY", dy);
        setOneAttribute(dump, "Y_STEPS", ny);
        setOneAttribute(dump, "Z_START", z0);
        setOneAttribute(dump, "DZ", dz);
        setOneAttribute(dump, "Z_STEPS", nz);
        setOneAttribute(dump, "T_START", t0);
        setOneAttribute(dump, "DT", dt);
        setOneAttribute(dump, "T_STEPS", nt);
        Attributes::setString(*dump->findAttribute("FILE_NAME"), filename);
    }

    void setOriginCyl(DumpEMFields* dump, const double xc, const double yc, const double zc) {
        setOneAttribute(dump, "CYL_ORIGIN_X", xc);
        setOneAttribute(dump, "CYL_ORIGIN_Y", yc);
        setOneAttribute(dump, "CYL_ORIGIN_Z", zc);
    }

    void setAttributesCyl(
            DumpEMFields* dump, const double r0, const double dr, const double nr,
            const double phi0, const double dphi, const double nphi, const double y0,
            const double dy, const double ny, const double t0, const double dt, const double nt,
            const std::string& filename) {
        setOneAttribute(dump, "R_START", r0);
        setOneAttribute(dump, "DR", dr);
        setOneAttribute(dump, "R_STEPS", nr);
        setOneAttribute(dump, "PHI_START", phi0);
        setOneAttribute(dump, "DPHI", dphi);
        setOneAttribute(dump, "PHI_STEPS", nphi);
        setOneAttribute(dump, "Y_START", y0);
        setOneAttribute(dump, "DY", dy);
        setOneAttribute(dump, "Y_STEPS", ny);
        setOneAttribute(dump, "T_START", t0);
        setOneAttribute(dump, "DT", dt);
        setOneAttribute(dump, "T_STEPS", nt);
        Attributes::setString(*dump->findAttribute("FILE_NAME"), filename);
        Attributes::setPredefinedString(*dump->findAttribute("COORDINATE_SYSTEM"), "cYLindriCAL");
    }

    TEST(TestDumpEMFields, ConstructorDestructor) {
        // not executed, so not registered
        const auto* dump1 =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMP1").release();
        delete dump1;
        // executed, so registered
        auto* dump2 =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMP2").release();
        setAttributesCart(dump2, 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., "/dev/null");
        dump2->execute();
        delete dump2;
        DumpEMFields::clearDumps();
    }

    void execute_throws(DumpEMFields* dump, const std::string& reason) {
        try {
            dump->execute();
            EXPECT_TRUE(false) << reason;
        } catch (OpalException&) {
            // pass;
        }
    }

    TEST(TestDumpEMFields, executeTest) {
        gmsg = new Inform(nullptr, -1);
        // dump the fields
        auto dump1Object =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMPEMFIELDS");
        DumpEMFields& dump1 = *dump1Object;
        execute_throws(&dump1, "should throw due to nsteps < 1");
        setAttributesCart(&dump1, 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., "/dev/null");
        dump1.execute();  // should be okay (normal)
        ElementSet elements;
        elements.insert(std::make_shared<MockComponent>());
        EXPECT_NO_THROW(writeEMFieldDumps(DumpEMFields::requests(), elements));
        setAttributesCart(
                &dump1, -1., -1., 1., -1., -1., 1., -1., -1., 1., 1., 1., 1., "/dev/null");
        dump1.execute();  // should be okay (-ve step is okay)
        setAttributesCart(
                &dump1, -1., -1., 0., -1., -1., 1., -1., -1., 1., 1., 1., 1., "/dev/null");
        execute_throws(&dump1, "should throw due to nsteps x < 1");
        setAttributesCart(
                &dump1, -1., -1., 1., -1., -1., 0., -1., -1., 1., 1., 1., 1., "/dev/null");
        execute_throws(&dump1, "should throw due to nsteps y < 1");
        setAttributesCart(
                &dump1, -1., -1., 1., -1., -1., 1., -1., -1., 0., 1., 1., 1., "/dev/null");
        execute_throws(&dump1, "should throw due to nsteps z < 1");
        setAttributesCart(
                &dump1, -1., -1., 1., -1., -1., 1., -1., -1., 1., 1., 1., 0., "/dev/null");
        execute_throws(&dump1, "should throw due to nsteps t < 1");
        setAttributesCart(
                &dump1, -1., -1., 1., -1., -1., 1., -1., -1., 1.5, 2., 2., 1., "/dev/null");
        execute_throws(&dump1, "should throw due to nsteps not integer");
        DumpEMFields::clearDumps();
    }

    void clear_files(std::set<std::string> const& files) {
        std::string auxDirectory = OpalData::getInstance()->getAuxiliaryOutputDirectory();

        for (const std::string& fname : files) {
            std::filesystem::remove(Util::combineFilePath({auxDirectory, fname}));
        }
    }

    TEST(TestDumpEMFields, writeFieldsCartTest) {
        opalx::test::TemporaryDirectory directory("opalx-dump-fields");
        const std::string auxDirectory = directory.path().string();
        gmsg                           = new Inform(nullptr, -1);
        std::string fname1             = (directory.path() / "test5").string();
        std::string fname2             = (directory.path() / "test6").string();
        std::string fname3             = (directory.path() / "test7").string();
        std::string fname4             = (directory.path() / "test8").string();

        clear_files({fname1, fname2, fname3, fname4});
        auto dump1Object =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMPEMFIELDS");
        DumpEMFields& dump1 = *dump1Object;
        setAttributesCart(&dump1, 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., fname1);
        dump1.execute();
        auto dump2Object =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMPEMFIELDS");
        DumpEMFields& dump2 = *dump2Object;
        setAttributesCart(&dump2, 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., fname2);
        dump2.execute();
        auto dump3Object =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMPEMFIELDS");
        DumpEMFields& dump3 = *dump3Object;
        setAttributesCart(&dump3, 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., 1., fname3);
        // note we don't execute dump3; so it should not be written
        auto dump4Object =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMPEMFIELDS");
        DumpEMFields& dump4 = *dump4Object;
        setAttributesCart(&dump4, 0.1, 0.1, 3., -0.1, 0.2, 2., 0.2, 0.3, 2., 1., 1., 2., fname4);
        dump4.execute();
        ElementSet elements;
        elements.insert(std::make_shared<MockComponent>());
        try {
            writeEMFieldDumps(DumpEMFields::requests(), elements);
        } catch (OpalException& exc) {
            EXPECT_TRUE(false) << "Threw OpalException on writefields: " << exc.what() << std::endl;
        }
        std::ifstream fin1(Util::combineFilePath({auxDirectory, fname1}));
        EXPECT_TRUE(fin1.good());
        std::ifstream fin2(Util::combineFilePath({auxDirectory, fname2}));
        EXPECT_TRUE(fin2.good());
        std::ifstream fin3(Util::combineFilePath({auxDirectory, fname3}));
        EXPECT_FALSE(fin3.good());  // does not exist
        std::ifstream fin4(Util::combineFilePath({auxDirectory, fname4}));
        EXPECT_TRUE(fin4.good());
        int n_lines;
        fin4 >> n_lines;
        EXPECT_EQ(n_lines, 24);
        std::string test_line;
        for (size_t i = 0; i < 12; ++i) {
            std::getline(fin4, test_line);
        }
        std::vector line(10, 0.);
        for (size_t line_index = 0; line_index < 24; ++line_index) {
            double tol = 1e-9;
            for (size_t i = 0; i < 10; ++i) {
                fin4 >> line[i];
            }
            if (line_index == 0) {
                EXPECT_NEAR(line[0], 0.1, tol);
                EXPECT_NEAR(line[1], -0.1, tol);
                EXPECT_NEAR(line[2], 0.2, tol);
                EXPECT_NEAR(line[3], 1., tol);
            }
            if (line[1] < 0.) {
                EXPECT_NEAR(line[4], line[0], tol);
                EXPECT_NEAR(line[5], line[1], tol);
                EXPECT_NEAR(line[6], line[2], tol);
            } else {
                EXPECT_NEAR(line[4], 0., tol);
                EXPECT_NEAR(line[5], 0., tol);
                EXPECT_NEAR(line[6], 0., tol);
            }
            EXPECT_NEAR(line[7] * Units::MVpm2Vpm, -line[4], tol);
            EXPECT_NEAR(line[8] * Units::MVpm2Vpm, -line[5], tol);
            EXPECT_NEAR(line[9] * Units::MVpm2Vpm, -line[6], tol);
        }
        clear_files({fname1, fname2, fname3, fname4});
        DumpEMFields::clearDumps();
    }

    TEST(TestDumpEMFields, cylindricalStepsTest) {
        gmsg = new Inform(nullptr, -1);
        auto dumpObject =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMPEMFIELDS");
        DumpEMFields& dump = *dumpObject;
        // X_STEPS and Z_STEPS are not set: only the counts of the cylindrical grid are checked.
        setAttributesCyl(&dump, 0.1, 0.1, 3., 0., 0.1, 4., 0., 0.1, 1., 0., 1., 1., "/dev/null");
        EXPECT_NO_THROW(dump.execute());
        setAttributesCyl(&dump, 0.1, 0.1, 0., 0., 0.1, 4., 0., 0.1, 1., 0., 1., 1., "/dev/null");
        execute_throws(&dump, "should throw due to nsteps r < 1");
        setAttributesCyl(&dump, 0.1, 0.1, 2.5, 0., 0.1, 4., 0., 0.1, 1., 0., 1., 1., "/dev/null");
        execute_throws(&dump, "should throw due to nsteps r not integer");
        setAttributesCyl(&dump, 0.1, 0.1, 3., 0., 0.1, 0., 0., 0.1, 1., 0., 1., 1., "/dev/null");
        execute_throws(&dump, "should throw due to nsteps phi < 1");
        setAttributesCyl(&dump, 0.1, 0.1, 3., 0., 0.1, 1.5, 0., 0.1, 1., 0., 1., 1., "/dev/null");
        execute_throws(&dump, "should throw due to nsteps phi not integer");
        ASSERT_EQ(DumpEMFields::requests().size(), 1u);
        EXPECT_TRUE(DumpEMFields::requests()[0].cylindrical);
        DumpEMFields::clearDumps();
    }

    TEST(TestDumpEMFields, writeFieldsCylTest) {
        opalx::test::TemporaryDirectory directory("opalx-dump-fields");
        gmsg                       = new Inform(nullptr, -1);
        const std::string fnameCyl = (directory.path() / "testCyl").string();
        auto dumpObject =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMPEMFIELDS");
        DumpEMFields& dump = *dumpObject;
        setAttributesCyl(
                &dump, 0.1, 0.1, 3., 90. * Units::deg2rad, 45. * Units::deg2rad, 16, 0.2, 0.3, 2.,
                1., 1., 2., fnameCyl);
        dump.execute();
        // The box of the mock reaches up to y = 1, so it has field at phi = 0, 45 and 90 deg.
        ElementSet elements;
        elements.insert(std::make_shared<MockComponent>(1.));
        EXPECT_NO_THROW(writeEMFieldDumps(DumpEMFields::requests(), elements));
        std::ifstream fin(fnameCyl);
        ASSERT_TRUE(fin.good());
        int n_lines;
        fin >> n_lines;
        EXPECT_EQ(n_lines, 192);
        std::string test_line;
        for (size_t i = 0; i < 12; ++i) {
            std::getline(fin, test_line);
        }
        std::vector line(10, 0.);
        int withField = 0;
        for (int line_index = 0; line_index < 192; ++line_index) {
            constexpr double tol = 1e-9;
            for (size_t i = 0; i < 10; ++i) {
                fin >> line[i];
            }
            ASSERT_TRUE(fin.good()) << line_index;
            if (line_index == 0) {
                EXPECT_NEAR(line[0], 0.1, tol);
                EXPECT_NEAR(line[1], 90, tol);
                EXPECT_NEAR(line[2], 0.2, tol);
                EXPECT_NEAR(line[3], 1., tol);
            }
            if (std::fmod(line[1], 360.) < 91.) {
                ++withField;
                EXPECT_NEAR(line[4], line[0], tol) << line_index;
                EXPECT_NEAR(line[5], 0., tol) << line_index;
                EXPECT_NEAR(line[6], line[2], tol) << line_index;
            } else {
                EXPECT_NEAR(line[4], 0., tol) << line_index;
                EXPECT_NEAR(line[5], 0., tol) << line_index;
                EXPECT_NEAR(line[6], 0., tol) << line_index;
            }
            EXPECT_NEAR(line[7] * Units::MVpm2Vpm, -line[4], tol);
            EXPECT_NEAR(line[8] * Units::MVpm2Vpm, -line[5], tol);
            EXPECT_NEAR(line[9] * Units::MVpm2Vpm, -line[6], tol);
        }
        // 6 of the 16 angles, 3 radii, 2 heights, 2 times.
        EXPECT_EQ(withField, 72);
        DumpEMFields::clearDumps();
    }

    TEST(TestDumpEMFields, writeFieldsCylOriginTest) {
        opalx::test::TemporaryDirectory directory("opalx-dump-fields");
        gmsg                        = new Inform(nullptr, -1);
        const std::string fnameCyl1 = (directory.path() / "testCyl1").string();
        const std::string fnameCyl2 = (directory.path() / "testCyl2").string();
        auto dump1Object =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMPEMFIELDS");
        setAttributesCyl(
                dump1Object.get(), 0.1, 0., 1., 45. * Units::deg2rad, 0., 1, -0.1, 0., 1., 1., 0.,
                1., fnameCyl1);
        dump1Object->execute();
        auto dump2Object =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMPEMFIELDS");
        setAttributesCyl(
                dump2Object.get(), 0.1, 0., 1., 45. * Units::deg2rad, 0., 1, -0.1, 0., 1., 1., 0.,
                1., fnameCyl2);
        setOriginCyl(dump2Object.get(), 0.01, 0.02, 0.03);
        dump2Object->execute();
        ElementSet elements;
        elements.insert(std::make_shared<MockComponent>());
        EXPECT_NO_THROW(writeEMFieldDumps(DumpEMFields::requests(), elements));

        const auto readLine = [](const std::string& fname) {
            std::ifstream fin(fname);
            EXPECT_TRUE(fin.good());
            int n_lines = 0;
            fin >> n_lines;
            EXPECT_EQ(n_lines, 1);
            std::string test_line;
            for (size_t i = 0; i < 12; ++i) {
                std::getline(fin, test_line);
            }
            std::vector line(10, 0.);
            for (size_t i = 0; i < 10; ++i) {
                fin >> line[i];
            }
            return line;
        };
        const std::vector<double> line1 = readLine(fnameCyl1), line2 = readLine(fnameCyl2);
        // Same grid node, so the same coordinates; the shifted origin moves the lab point.
        for (size_t i = 0; i < 4; ++i) {
            EXPECT_EQ(line1[i], line2[i]) << i;
        }
        for (size_t i = 4; i < 10; ++i) {
            EXPECT_NE(line1[i], line2[i]) << i;
        }
        DumpEMFields::clearDumps();
    }

    TEST(TestDumpEMFields, CouldNotOpenFile) {
        opalx::test::TemporaryDirectory directory("opalx-dump-fields");
        const std::string auxDirectory = directory.path().string();
        gmsg                           = new Inform(nullptr, -1);
        std::string fname = directory.path().string();  // Opening a directory for write fails
        auto dumpObject =
                opalx::test::makeKeywordObject<DumpEMFields>("DUMPEMFIELDS", "DUMPEMFIELDS");
        DumpEMFields& dump = *dumpObject;
        setAttributesCart(&dump, 0.1, 0.1, 3., 0.2, 0.3, 2., 0.1, 0.1, 2., 1., 1., 2., fname);
        dump.execute();
        ElementSet elements;
        elements.insert(std::make_shared<MockComponent>());
        EXPECT_ANY_THROW(writeEMFieldDumps(DumpEMFields::requests(), elements));
        DumpEMFields::clearDumps();
    }
}  // namespace
