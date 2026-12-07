//
// Class Monitor
//   Defines a beam position monitor.
//
#ifndef OPALX_Monitor_HH
#define OPALX_Monitor_HH

#include "AbsBeamline/ElementBase.h"
#include "PartBunch/PartBunch.h"
#include "Structure/LossDataSink.h"

#include <cmath>
#include <memory>
#include <string>

/**
 * @brief MONITOR: records the particles that pass the plane z = 0 of its own frame.
 *
 * A monitor has no field for the bunch. A TYPE SPATIAL monitor records every particle that
 * passes the plane forward, from z < 0 to z >= 0 (applyPlanes()). A TYPE TEMPORAL monitor
 * records no single particles; it saves the whole bunch when the reference particle passes.
 * Both record the reference particle when it passes the plane forward (applyPlanesOnHost()).
 */
class Monitor : public FramelessElement {
public:
    /// Constructor with given name.
    explicit Monitor(const std::string& name);

    Monitor();
    Monitor(const Monitor&);
    ~Monitor() override;

    bool hasPlanes() const override { return true; }

    /**
     * @brief For a TYPE SPATIAL monitor that is online, record every particle of @p pc whose
     *        piece of @p path passed the plane forward.
     *
     * With a and b the start and the end of the piece in the monitor's frame, the particle
     * passed if a_z < 0 and b_z >= 0, at the fraction f = -a_z / (b_z - a_z). Recorded, in the
     * monitor's frame: the point a + f (b - a), the momentum p0 + f (p - p0) from the start
     * momentum p0 to the end momentum p (on a drift both are the same), and the time
     * StraightPath::timeAt() with the particle's own dt.
     */
    void applyPlanes(
            const std::shared_ptr<ParticleContainer_t>& pc, const RigidTransform& toLocal,
            const StraightPath& path) override;

    /**
     * @brief If @p record and the monitor is online, record the reference particle if its piece
     *        of path from @p start to @p end passed the plane forward, with the test of
     *        applyPlanes(). Never changes @p end; returns false.
     *
     * The reference row holds, in the lab frame, the point on the plane and the momentum there,
     * interpolated as in applyPlanes(); the time at the fraction f of the piece; the path length
     * of the first beam at the start of the step plus the distance from its stored reference
     * position (which the tracker moves on after the reference step) to the point; and the step
     * number. A TYPE TEMPORAL monitor then saves the bunch (driftToCorrectPositionAndSave()).
     */
    bool applyPlanesOnHost(
            const track_reference::State& start, track_reference::State& end, double startTime,
            double endTime, bool record) override;

    /// Takes ASCIIDUMP and COMPUTEPERCENTILES.
    void setRunValues(
            const opalx::run::OptionValues& options,
            const opalx::run::RunContext& context) override;

    virtual void initialise(PartBunch_t* bunch) override;

    virtual void goOffline() override;

    virtual ElementType getType() const override;

    virtual void getFieldExtent(double& zBegin, double& zEnd) const override;

    void setCollectionType(CollectionType type);

    virtual int getRequiredNumberOfTimeSteps() const override;

private:
    /**
     * @brief The fraction of the straight piece from @p a to @p b (monitor frame, m) at which it
     *        passes the plane z = 0 forward, from a_z < 0 to b_z >= 0; -1 if it does not.
     */
    KOKKOS_INLINE_FUNCTION static double passedFraction(
            const Vector_t<double, 3>& a, const Vector_t<double, 3>& b) {
        return a(2) < 0.0 && b(2) >= 0.0 ? -a(2) / (b(2) - a(2)) : -1.0;
    }

    /**
     * @brief Add a row for each particle of the first beam, in the frame at the point @p refR
     *        with its z axis along @p refP (both in the monitor's frame), at the time @p time
     *        (s) when the reference passed the plane.
     *
     * The particles are at the end of the step, the bunch time; each goes back along its
     * momentum by c (bunch time - @p time) beta. The momenta stay in the bunch frame.
     */
    void driftToCorrectPositionAndSave(
            const Vector_t<double, 3>& refR, const Vector_t<double, 3>& refP, double time);

    Monitor& operator=(const Monitor&) = delete;

    std::string filename_m; /**< The name of the output file */
    CollectionType type_m;
    unsigned int numPassages_m;

    // Run values, see setRunValues(); the defaults are those of a fresh run without OPTION.
    bool asciiDump_m          = false;
    bool computePercentiles_m = false;

    std::unique_ptr<LossDataSink> lossDs_m;

    static const double halfLength_s;
};

inline void Monitor::setCollectionType(CollectionType type) { type_m = type; }

inline int Monitor::getRequiredNumberOfTimeSteps() const { return 1; }

#endif  // OPALX_Monitor_HH
