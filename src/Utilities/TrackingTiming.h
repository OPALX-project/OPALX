// Copyright (c) 2026, Paul Scherrer Institut, Villigen PSI, Switzerland
#ifndef OPALX_TRACKING_TIMING_H
#define OPALX_TRACKING_TIMING_H

#include <Kokkos_Core.hpp>
#include <array>
#include <cstdlib>
#include <cstring>
#include <map>
#include <ostream>
#include "Utility/IpplTimings.h"

/** Opt-in completed-device wall scopes. Fixed registration on every rank;
 * no MPI barriers. The environment is sampled once, before any scopes run. */
namespace tracking_timing {
    enum class Stage {
        Setup,
        Loop,
        Step,
        Control,
        SpaceCharge,
        External,
        Spin,
        Transport1,
        Transport2,
        Processes,
        Reference,
        Apertures,
        Losses,
        Probes,
        ProbeSave,
        Output,
        EndStep,
        Final,
        SCPrepare,
        RefAdvance,
        RefFrame,
        ApertureQuery,
        ApertureFrames,
        ApertureMark,
        OutputMoments,
        OutputFields,
        OutputWrite,
        OutputLog,
        ProbeReset,
        ProbeKernel,
        ProbeValidate,
        ProbeCopy,
        ProbeRecords,
        PoissonReset,
        PoissonFlags,
        PoissonOccupancy,
        PoissonHost,
        PoissonSelect,
        PoissonBatchReset,
        PoissonSlices,
        PoissonGreen,
        PoissonGhost,
        PlanInitial,
        PlanBuffers,
        PlanFull,
        PlanTail,
        Boundary,
        Count
    };
    inline constexpr std::array<const char*, static_cast<size_t>(Stage::Count)> names = {
            "Trk setup",        "Trk loop",      "Trk step",        "Trk control",
            "Trk space charge", "Trk external",  "Trk spin",        "Trk transport 1",
            "Trk transport 2",  "Trk processes", "Trk reference",   "Trk apertures",
            "Trk losses",       "Trk probes",    "Trk probe save",  "Trk output",
            "Trk end step",     "Trk final",     "Trk SC prepare",  "Ref advance",
            "Ref frame",        "Apt query",     "Apt frames",      "Apt mark",
            "Out moments",      "Out fields",    "Out write",       "Out log",
            "Probe reset",      "Probe kernel",  "Probe validate",  "Probe copy",
            "Probe records",    "Psn reset",     "Psn flags",       "Psn occupancy",
            "Psn host copy",    "Psn select",    "Psn batch reset", "Psn slice upload",
            "Psn Green copy",   "Psn ghosts",    "Plan initial",    "Plan buffers",
            "Plan full",        "Plan tail",     "Trk boundary"};

    inline bool enabled() {
        static const bool value = [] {
            const char* option = std::getenv("OPALX_PROFILE_TRACKING");
            return option && std::strcmp(option, "1") == 0;
        }();
        return value;
    }
    inline const auto& timers() {
        static const auto refs = [] {
            std::array<IpplTimings::TimerRef, names.size()> result{};
            for (size_t i = 0; i < names.size(); ++i)
                result[i] = IpplTimings::getTimer(names[i]);
            return result;
        }();
        return refs;
    }
    inline void initialize() {
        if (enabled()) (void)timers();
    }

    class Region {
    public:
        explicit Region(Stage stage, bool active = true) : active_m(active) { switchTo(stage); }
        ~Region() { stop(); }
        Region(const Region&)            = delete;
        Region& operator=(const Region&) = delete;
        void stop() {
            if (running_m) {
                Kokkos::fence("tracking profile end");
                IpplTimings::stopTimer(timer_m);
                running_m = false;
            }
        }
        /** Adjacent phases share a lifetime; stopped regions can be restarted. */
        void switchTo(Stage stage) {
            stop();
            if (active_m && enabled()) {
                timer_m = timers()[static_cast<size_t>(stage)];
                Kokkos::fence("tracking profile begin");
                IpplTimings::startTimer(timer_m);
                running_m = true;
            }
        }

    private:
        IpplTimings::TimerRef timer_m{};
        bool running_m = false;
        bool active_m;
    };

    template <class Work>
    void timed(Stage stage, Work&& work) {
        Region timer(stage);
        work();
    }

    inline thread_local bool inApertures = false;
    class ApertureContext {
    public:
        ApertureContext() : previous_m(inApertures) { inApertures = enabled(); }
        ~ApertureContext() { inApertures = previous_m; }
        ApertureContext(const ApertureContext&)            = delete;
        ApertureContext& operator=(const ApertureContext&) = delete;

    private:
        bool previous_m;
    };

    struct BatchCounts {
        size_t calls = 0, misses = 0;
    };
    inline std::map<int, BatchCounts>& batchCounts() {
        static std::map<int, BatchCounts> counts;
        return counts;
    }
    inline void recordBatch(int count, bool cached) {
        if (!enabled()) return;
        auto& entry = batchCounts()[count];
        ++entry.calls;
        if (!cached) ++entry.misses;
    }
    /** Rank-local; includes initialization warmup. Caller chooses the printing rank. */
    inline void printBatchCounts(std::ostream& out) {
        if (!enabled()) return;
        for (const auto& [count, entry] : batchCounts())
            out << "Tracking profile batch count=" << count << " calls=" << entry.calls
                << " plan_misses=" << entry.misses << '\n';
    }
}  // namespace tracking_timing
#endif
