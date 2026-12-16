// Copyright (c) 2026, Paul Scherrer Institut, Villigen PSI, Switzerland
#ifndef OPALX_EXTERNAL_FIELD_TIMING_H
#define OPALX_EXTERNAL_FIELD_TIMING_H

#include <Kokkos_Core.hpp>
#include <array>
#include <cstdlib>
#include <cstring>
#include "Utility/IpplTimings.h"

/** Internal, opt-in wall timers for completed external-field device work.
 * Set OPALX_PROFILE_EXTERNAL_FIELDS=1 before process startup. Each boundary
 * fences Kokkos, but never adds an MPI barrier. Profiling therefore changes
 * synchronization and must not be used as an uninstrumented speed benchmark.
 * All names are registered together, including stages unused on a given rank.
 */
namespace external_field_timing {
    enum class Stage {
        SourceLoss,
        FieldPass,
        MonitorPass,
        Bounds,
        Candidates,
        CandidateAlloc,
        CandidateScan,
        CandidateCopy,
        CandidateHost,
        PathQuery,
        CandidateOrder,
        FrameSetup,
        ToLocal,
        ElementApply,
        ToBunch,
        FFAZero,
        FFANonzero,
        FFAAlloc,
        FFACoordinates,
        FFAPhi,
        FFAFringe,
        FFAField,
        FFARelease,
        Count
    };

    inline constexpr std::array<const char*, static_cast<size_t>(Stage::Count)> names = {
            "Ext source loss",     "Ext field pass",      "Ext monitor pass",
            "Ext bounds",          "Ext candidates",      "Ext candidate alloc",
            "Ext candidate scan",  "Ext candidate copy",  "Ext candidate host",
            "Ext path query",      "Ext candidate order", "Ext frame setup",
            "Ext frame to local",  "Ext element apply",   "Ext frame to bunch",
            "Ext FFA zero",        "Ext FFA nonzero",     "Ext FFA alloc",
            "Ext FFA coordinates", "Ext FFA phi copy",    "Ext FFA fringe",
            "Ext FFA field",       "Ext FFA release"};

    inline bool enabled() {
        static const bool value = [] {
            const char* option = std::getenv("OPALX_PROFILE_EXTERNAL_FIELDS");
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

    inline thread_local bool inExternalFields = false;

    /** Limit shared traversal timers to external fields, excluding apertures. */
    class Context {
    public:
        Context() : previous_m(inExternalFields) {
            initialize();
            inExternalFields = enabled();
        }
        ~Context() { inExternalFields = previous_m; }
        Context(const Context&)            = delete;
        Context& operator=(const Context&) = delete;

    private:
        bool previous_m;
    };

    /** Host scope around completed Kokkos work; inactive scopes add no fences. */
    class Region {
    public:
        explicit Region(Stage stage) : running_m(inExternalFields) {
            if (running_m) {
                timer_m = timers()[static_cast<size_t>(stage)];
                Kokkos::fence();
                IpplTimings::startTimer(timer_m);
            }
        }
        ~Region() { stop(); }
        Region(const Region&)            = delete;
        Region& operator=(const Region&) = delete;

        void stop() {
            if (running_m) {
                Kokkos::fence();
                IpplTimings::stopTimer(timer_m);
                running_m = false;
            }
        }

    private:
        IpplTimings::TimerRef timer_m{};
        bool running_m;
    };
}  // namespace external_field_timing
#endif
