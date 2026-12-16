//
// Namespace Options
//   The global OPAL option flags.
//   This namespace contains the global option flags.
//
// Copyright (c) 200x - 2020, Paul Scherrer Institut, Villigen PSI, Switzerland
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
#ifndef OPTIONS_HH
#define OPTIONS_HH

#include "Utilities/ExpressionRandom.h"

#include <array>
#include <string>

enum class DumpFrame : unsigned short { GLOBAL, BUNCH_MEAN, REFERENCE };

namespace Options {
    /// Parse input without executing simulation or output commands (CLI only).
    extern bool parseOnly;
    /// Internal, scoped syntax traversal of an inactive body; never a CLI option.
    /// Suppresses expression evaluation and publishing definitions to the live input.
    extern bool syntaxOnly;

    /// Echo flag.
    //  If true, print an input echo.
    extern bool echo;

    /// Info flag.
    //  If true, print informative messages.
    extern bool info;
    extern int infoLevel;

    /// Requested FFT2D5 slice batch size; zero (no --2D5BatchSize) uses the default of 64.
    extern int fft2d5BatchSize;

    /// Trace flag.
    //  If true, print CPU time before and after each command.
    extern bool mtrace;

    /// Warn flag.
    //  If true, print warning messages.
    extern bool warn;
    extern int warnLevel;

    //  The global random generator.
    extern Random rangen;

    /// The current random seed.
    extern int seed;

    /// The frequency to dump the phase space, i.e. dump data when
    /// step%psDumpFreq==0; 0 disables phase space dumps.
    extern int psDumpFreq;

    /// Optional phase-space dump frequency for particle container 0.
    /// A negative value follows psDumpFreq; 0 disables container-0 HDF5 dumps.
    extern int c0PsDumpFreq;

    /// The frequency to dump statistical values, i.e. dump data when
    /// step%statDumpFreq==0; 0 disables statistical dumps.
    extern int statDumpFreq;

    /// The frequency to write a restart checkpoint after completed integration steps;
    /// 0 disables checkpointing.
    extern int checkpointFreq;

    /// The frequency to print per-step tracking status lines; 0 disables them.
    extern int stepInfoFreq;

    /// The frequency to print per-rank particle distribution tables; 0 disables them.
    extern int printRankDistrFreq;

    /// phase space dump flag for OPAL-cycl
    //  if true, dump phase space after each turn
    extern bool psDumpEachTurn;

    /// flag to decide in which coordinate frame the phase space will be dumped for OPAL-cycl
    //  - GLOBAL, in Cartesian frame of the global particle
    //  - BUNCH_MEAN, in Cartesian frame of the bunch mean
    //  - REFERENCE, in Cartesian frame of the reference (0) particle
    extern DumpFrame psDumpFrame;

    /// If true, store `Q`/`M` as per-particle attributes (accessible via
    /// `getQView()`/`getMView()`). If false (default), use a single shared value per container to
    /// save memory.
    extern bool useQMAttributes;

    /// The frequency to dump single particle trajectory of particles with ID = 0 & 1
    extern int sptDumpFreq;

    /// The frequency to do particles repartition for better load balance between nodes
    extern int repartFreq;

    /// The number of bins that have to be emitted before the bin are squashed into a single bin
    extern int minBinEmitted;

    /// The number of steps into the simulation before the bins are squashed into a single bin
    extern int minStepForRebin;

    /// The frequency to reset energy bin ID for all particles
    extern int rebinFreq;

    /// The frequency to solve space charge fields.
    extern int scSolveFreq;

    // How many small timesteps are inside the large timestep used in multiple time stepping (MTS)
    // integrator
    extern int mtsSubsteps;

    // If the distance of a particle to bunch mass larger than remotePartDel times of the rms size
    // of the bunch in any dimension, the particle will be deleted artifically to hold the accuracy
    // of space charge calculation. The default setting of -1 stands for no deletion.
    extern double remotePartDel;

    extern bool rhoDump;

    extern bool ebDump;

    extern bool rankDump;

    extern bool csrDump;

    // the number of refinements of the search range for the phase with maximum energy
    // if eq 0 then no autophase
    // if true opal find the phases in the cavities, such that the energy gain is at maximum
    extern int autoPhase;

    // Options for the Belos solver
    /// RCG: cycle length
    extern int numBlocks;
    /// RCG: number of recycle blocks
    extern int recycleBlocks;
    /// number of old left hand sides used to extrapolate a new start vector
    extern int nLHS;

    /// If true create symmetric distribution
    extern bool cZero;

    /// random number generator
    extern std::string rngtype;

    /// If true HDF5 files are written
    extern bool enableHDF5;

    /// If true VTK files are written
    extern bool enableVTK;

    /// Enable reference sampling, element map attachment and combined-map stdout diagnostics
    /// during design-orbit threading (default false); secondary species do not overwrite them.
    extern bool enableLinearTransferMaps;
    /// Additional perturbation-size Richardson levels (0..4, default 0), not DT refinement.
    extern unsigned linearTransferMapRichardsonLevels;
    /// Starting amplitudes in (x,x',y,y',zeta,delta) coordinates, each defaulting to 1e-3.
    /// Metres for x,y,zeta; dimensionless for slopes and relative momentum deviation delta.
    extern std::array<double, 6> linearTransferMapSteps;
    /// Ray integrator shared by map-enabled reference and perturbed rays: BORIS (default),
    /// RK4 or DOP853. Fixed nominal DT; does not select the production bunch integrator.
    extern std::string linearTransferMapIntegrator;

    extern bool asciidump;

    /// Governs how many sigmas away particles are deleted
    extern double boundpDestroy;

    extern double beamHaloBoundary;

    /// Do closed orbit and tune calculation only.
    extern bool cloTuneOnly;

    // Using hard edge model for calculation of path length
    extern bool idealized;

    extern bool writeBendTrajectories;

    /// OPALX release the input was written for, packed as major * 10000 + minor * 100.
    /// Defaults to this release, so an input without OPTION, VERSION always runs; only an
    /// older stated version can be stopped by the input change check in TrackRun::execute().
    extern int version;

    extern bool memoryDump;

    /// The constant parameter C to shift halo, by < w^4 > / < w^2 > ^2 - C (w=x,y,z)
    extern double haloShift;

    /// The frequency to delete particles (currently: OPAL-cycl only)
    extern unsigned int delPartFreq;

    extern bool computePercentiles;

    /// If true, every `BunchStateHandler` setter performs an `ippl::Comm->allreduce`
    /// so that the flag is guaranteed to be consistent across MPI ranks, even if the
    /// caller set it on a subset of ranks. Off by default because the extra
    /// collective on every state change has a noticeable cost in tight loops; enable
    /// it only for debugging or in contexts where rank-local divergence is possible.
    extern bool aggressiveStateSync;

    /// The threshold for triggering load balancing. If the ratio difference of particles in a rank
    /// exceeds this threshold, load balancing will be triggered. Default is 0.05 (5%). This
    /// threshold is only tested every `repartFreq` steps.
    extern double loadBalancingThreshold;

    /// Share of the ORB weight that follows the P3M pair count instead of the particle count, in
    /// [0, 1]. Default is 0 (particle counts only).
    extern double loadBalancingPairWeight;
}  // namespace Options

#endif  // OPAL_Options_HH
