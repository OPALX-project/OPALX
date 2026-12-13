#ifndef OPALX_FIELD_EVALUATION_TIME_H
#define OPALX_FIELD_EVALUATION_TIME_H

#include <Kokkos_Core.hpp>
#include <utility>

namespace opalx {
    /** Physical time in seconds for one external-field evaluation.
     * Newborns finish at the same endpoint as the full-duration particles.
     */
    struct FieldEvaluationTime {
        double stepStart    = 0.0;
        double stepDuration = 0.0;
        double fraction     = 0.0;
        bool birthsIncluded = false;

        KOKKOS_INLINE_FUNCTION double commonTime() const {
            return stepStart + fraction * stepDuration;
        }

        KOKKOS_INLINE_FUNCTION bool variesByParticle() const {
            return birthsIncluded && fraction != 1.0;
        }

        KOKKOS_INLINE_FUNCTION double delay(double activeDuration) const {
            return (1.0 - fraction) * (stepDuration - activeDuration);
        }

        KOKKOS_INLINE_FUNCTION double at(double activeDuration) const {
            return commonTime() + delay(activeDuration);
        }
    };

    /// Rotate the common RF scale pair (A cos(phi), -A sin(phi)) to the particle's phase.
    struct RFPhaseRotation {
        double cosine = 1.0;
        double sine   = 0.0;

        KOKKOS_INLINE_FUNCTION void apply(double& electric, double& magnetic) const {
            const double nextElectric = electric * cosine + magnetic * sine;
            magnetic                  = magnetic * cosine - electric * sine;
            electric                  = nextElectric;
        }
    };

    KOKKOS_INLINE_FUNCTION RFPhaseRotation
    rfPhaseRotation(const FieldEvaluationTime& time, double frequency, double activeDuration) {
        const double offset = frequency * time.delay(activeDuration);
        return {Kokkos::cos(offset), Kokkos::sin(offset)};
    }

    /// Host time models provide one common value or a device view for the emitting stages.
    template <class Value>
    struct FieldTimeSamples {
        Value common;
        Kokkos::View<Value*> values;

        KOKKOS_INLINE_FUNCTION Value operator()(std::size_t index) const {
            return values.data() ? values(index) : common;
        }
    };

    /// Optional device mask gates host time sampling for particles with distinct stage times.
    /// Callers requesting a common sample must first establish that it is needed.
    template <class Container, class Model>
    auto sampleFieldTimes(
            const Container& particles, const FieldEvaluationTime& time, Model model,
            const Kokkos::View<unsigned char*>& supported = {}) {
        using Value = decltype(model(time.commonTime()));
        FieldTimeSamples<Value> samples{};
        if (!time.variesByParticle()) {
            samples.common = model(time.commonTime());
            return samples;
        }

        const auto count     = particles.getLocalNum();
        const auto durations = Kokkos::create_mirror_view_and_copy(
                Kokkos::HostSpace(),
                Kokkos::subview(particles.dt.getView(), std::make_pair(std::size_t{0}, count)));
        decltype(Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), supported)) support;
        if (supported.data())
            support = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), supported);
        samples.values = Kokkos::View<Value*>("external field time samples", count);
        auto host      = Kokkos::create_mirror_view(samples.values);
        for (std::size_t i = 0; i < count; ++i) {
            // Endpoint births have no kick and need no external-field sample.
            host(i) = durations(i) != 0.0 && (!support.data() || support(i))
                              ? model(time.at(durations(i)))
                              : Value{};
        }
        Kokkos::deep_copy(samples.values, host);
        return samples;
    }
}  // namespace opalx

#endif
