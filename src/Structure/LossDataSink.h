//
// Class LossDataSink
//   This class writes file attributes to describe phase space of loss files
//
// Copyright (c) 2026, Paul Scherrer Institut, Villigen PSI, Switzerland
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
#ifndef LOSSDATASINK_H_
#define LOSSDATASINK_H_

#include "AbsBeamline/ElementBase.h"
#include "AbstractObjects/OpalParticle.h"

#include "H5hut.h"

#include <cstddef>
#include <fstream>
#include <functional>
#include <set>
#include <string>
#include <utility>
#include <vector>

struct SetStatistics {
    SetStatistics();

    std::string outputName_m;
    double spos_m;
    double refTime_m;  // ns
    double tmean_m;    // ns
    double trms_m;     // ns
    double totalCharge_m;
    double totalMass_m;
    double meanKineticEnergy_m;
    double stdKineticEnergy_m;
    double meanGamma_m;
    unsigned long nTotal_m;
    Vector_t<double, 3> RefPartR_m;
    Vector_t<double, 3> RefPartP_m;
    Vector_t<double, 3> rmin_m;
    Vector_t<double, 3> rmax_m;
    Vector_t<double, 3> rmean_m;
    Vector_t<double, 3> pmean_m;
    Vector_t<double, 3> rrms_m;
    Vector_t<double, 3> prms_m;
    Vector_t<double, 3> rprms_m;
    Vector_t<double, 3> normEmit_m;
    Vector_t<double, 3> geomEmit_m;
    Vector_t<double, 3> maxR_m;
    Vector_t<double, 3> rsqsum_m;
    Vector_t<double, 3> psqsum_m;
    Vector_t<double, 3> rpsum_m;
    Vector_t<double, 3> eps2_m;
    Vector_t<double, 3> eps_norm_m;
    Vector_t<double, 3> fac_m;

    Vector_t<double, 3> sixtyEightPercentile_m;
    Vector_t<double, 3> ninetyFivePercentile_m;
    Vector_t<double, 3> ninetyNinePercentile_m;
    Vector_t<double, 3> ninetyNine_NinetyNinePercentile_m;

    Vector_t<double, 3> normalizedEps68Percentile_m;
    Vector_t<double, 3> normalizedEps95Percentile_m;
    Vector_t<double, 3> normalizedEps99Percentile_m;
    Vector_t<double, 3> normalizedEps99_99Percentile_m;
};

namespace std {
    template <>
    struct less<SetStatistics> {
        bool operator()(const SetStatistics& x, const SetStatistics& y) const {
            return x.spos_m < y.spos_m;
        }
    };
}  // namespace std
enum class CollectionType : unsigned short { SPATIAL = 0, TEMPORAL };

/** @brief Collect particle records and write them through collective save().
 *
 * save() uses rank 0's file-creation decision on all ranks before opening files
 * or entering collective header output; filesystem inspection failures are also
 * published collectively. This keeps create/append ordering consistent even when
 * filesystem metadata becomes visible at different times on different ranks.
 * save() closes output files and synchronizes successful writes. Destruction of
 * an idle sink does not communicate, so it is safe during rank-local unwinding.
 * The fallback close of a still-open parallel HDF5 file remains collective:
 * rank-local exceptions during an active save require coordinated error handling.
 */
class LossDataSink {
public:
    LossDataSink() = default;

    /**
     * @param hdf5Save Write <outfn>.h5 with H5hut; otherwise the ASCII file <outfn>.loss.
     * @param computePercentiles Compute and write the percentile statistics of each set.
     */
    LossDataSink(
            std::string outfn, bool hdf5Save, CollectionType = CollectionType::TEMPORAL,
            bool computePercentiles = false);

    LossDataSink(const LossDataSink& rsh);
    ~LossDataSink() noexcept(false);

    bool inH5Mode() const { return h5hut_mode_m; }

    /**
     * @brief Write the rows and the reference rows, then clear them.
     *
     * In H5 mode each turn number that has rows on any rank becomes one H5 step, in rising order;
     * inside a step the rows keep the order in which they were added. A step gets the attributes
     * SPOS, TIME, RefPartR, RefPartP and GlobalTrackStep of the first reference row with its turn
     * number, and none of them if there is no such row. The ASCII file gets the rows in the order
     * in which they were added.
     * @param append Append to an existing output file; false replaces it.
     */
    void save(bool append);

    /**
     * @brief Keep a reference row.
     * @param turn The turn count of the reference particle's container; save() gives the row to
     *        the H5 step of the rows with the same turn.
     */
    void addReferenceParticle(
            const Vector_t<double, 3>& x, const Vector_t<double, 3>& p, double time, double spos,
            long long globalTrackStep, long long turn);

    /**
     * @brief Keep a row of @p particle.
     * @param turn How often the reference particle of the particle's container had passed its
     *        launch plane when the particle passed; 0 on an open line.
     */
    void addParticle(const OpalParticle& particle, long long turn = 0);

    size_t size() const;

    /// @brief The statistics of all rows as one set, with the first reference row; empty if no
    ///        rank has a row.
    std::set<SetStatistics> computeStatistics();

private:
    void writeFileAttribString(const char* attribute, const char* value);
    void writeStepAttribFloat64(const char* attribute, const h5_float64_t* value, h5_int64_t size);
    void writeStepAttribInt64(const char* attribute, const h5_int64_t* value, h5_int64_t size);
    void writeDataFloat64(const char* name, const h5_float64_t* value);
    void writeDataInt64(const char* name, const h5_int64_t* value);

    void setStep();
    void getNumSteps();
    void setNumParticles(h5_int64_t num);

    void openFile(const char* fname, h5_int32_t mode, h5_prop_t props);
    void closeFile();

    void openASCII() {
        if (ippl::Comm->rank() == 0) {
            os_m.open(fileName_m.c_str(), std::ios::out);
        }
    }
    void openH5(h5_int32_t mode = H5_O_WRONLY);

    void appendASCII() {
        if (ippl::Comm->rank() == 0) {
            os_m.open(fileName_m.c_str(), std::ios::app);
        }
    }

    void writeHeaderASCII();
    void writeHeaderH5();

    void saveASCII();

    /**
     * @brief Write the rows of turn @p turn as one H5 step, with the first reference row of that
     *        turn. Collective; writes nothing if no rank has a row of that turn. The rows must be
     *        sorted by turn (sortRowsByTurn()).
     */
    void saveH5(h5_int64_t turn);

    void closeASCII() {
        if (ippl::Comm->rank() == 0) {
            os_m.close();
        }
    }

    bool hasNoParticlesToDump() const;

    /// @brief Sort the rows by turn; rows of the same turn keep their order. Moves particles_m
    ///        and turns_m together.
    void sortRowsByTurn();

    /**
     * @brief The statistics over all ranks of the @p nLoc local rows from @p startIdx on, with
     *        the reference row @p refIdx; none if @p refIdx is not a reference row.
     */
    SetStatistics computeSetStatistics(size_t startIdx, size_t nLoc, size_t refIdx);

    // filename without extension
    std::string fileName_m;

    // write either in ASCII or H5hut format
    bool h5hut_mode_m = false;

    // used to write out data in ASCII mode
    std::ofstream os_m;

    /// used to write out data in H5hut mode
    h5_file_t H5file_m = 0;

    std::string outputName_m;

    /// Current record, or time step, of H5 file.
    h5_int64_t H5call_m = 0;

    std::vector<OpalParticle> particles_m;

    /// The turn of each row of particles_m, at the same index (addParticle()).
    std::vector<h5_int64_t> turns_m;

    /// True once any particle added through addParticle() carried a polarization
    /// vector. Controls whether polx/poly/polz columns appear in the lossfile.
    bool hasPolData_m = false;

    std::vector<Vector_t<double, 3>> RefPartR_m;
    std::vector<Vector_t<double, 3>> RefPartP_m;
    std::vector<h5_int64_t> globalTrackStep_m;
    std::vector<double> refTime_m;
    std::vector<double> spos_m;
    /// The turn of each reference row, at the same index (addReferenceParticle()).
    std::vector<h5_int64_t> refTurns_m;

    CollectionType collectionType_m = CollectionType::SPATIAL;
    bool computePercentiles_m       = false;
};

inline size_t LossDataSink::size() const { return particles_m.size(); }

inline std::set<SetStatistics> LossDataSink::computeStatistics() {
    std::set<SetStatistics> stats;

    auto setStats = computeSetStatistics(0, particles_m.size(), 0);
    if (setStats.nTotal_m > 0) {
        stats.insert(setStats);
    }

    return stats;
}

#endif
