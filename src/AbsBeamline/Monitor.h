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
#include <limits>
#include <memory>
#include <optional>
#include <string>

/**
 * @brief MONITOR and PROBE: record the particles that pass the plane z = 0 of their own frame.
 *
 * A monitor has no field for the bunch. A TYPE SPATIAL monitor records every particle that
 * passes the plane forward, from z < 0 to z >= 0 (applyPlanes()). A TYPE TEMPORAL monitor
 * records no single particles; it saves the whole bunch when the reference particle passes.
 * Both record the reference particle when it passes the plane forward (applyPlanesOnHost()).
 * Each row carries a turn number; in the H5 file each turn number that has rows is one step
 * (LossDataSink::save()), so an open line, where every row has turn 0, gives one step.
 *
 * A PROBE is a TYPE SPATIAL monitor with a range along x (setRange()): a passage counts only
 * where the particle meets the plane at RMIN <= x <= RMAX; y is not limited. The element lookup
 * then finds it in the box x from RMIN to RMAX (getFieldMapRange()), so its origin can be metres
 * away from the line it records on, at the centre of a ring or a cyclotron. A MONITOR has no
 * range: its passages count at any x.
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
     *        segment of @p path passed the plane forward.
     *
     * With a and b the start and the end of the segment in the monitor's frame, the particle
     * passed if a_z < 0 and b_z >= 0, at the fraction f = -a_z / (b_z - a_z), and if the point
     * a + f (b - a) lies in the range of setRange(), both ends included (passedInRange()).
     * Recorded, in the monitor's frame: that point, the momentum p0 + f (p - p0) from the start
     * momentum p0 to the end momentum p (on a drift both are the same), and the time
     * StraightPath::timeAt() with the particle's own dt, and the turn count of @p pc
     * (ParticleContainer::getTurns()). Marks no particle as lost: returns 0.
     */
    size_t applyPlanes(
            const std::shared_ptr<ParticleContainer_t>& pc, const RigidTransform& toLocal,
            const StraightPath& path) override;

    /**
     * @brief If @p record and the monitor is online, record the reference particle if its segment
     *        of path from the start of @p segment to @p end passed the plane forward, with the
     *        test of applyPlanes(), range included. Never changes @p end; returns false.
     *
     * A passage outside the range is neither recorded nor counted.
     *
     * The reference row holds, in the lab frame, the point on the plane and the momentum there,
     * interpolated as in applyPlanes(); the time at the fraction f of the segment; the path length
     * of the first beam at the start of the step plus the distance from its stored reference
     * position (which the tracker moves on after the reference step) to the point; the step
     * number; and the turn count of the first beam. A TYPE TEMPORAL monitor then saves the bunch
     * (driftToCorrectPositionAndSave()).
     */
    bool applyPlanesOnHost(
            const PartData& particle, const track_reference::Segment& segment,
            track_reference::State& end, bool record) override;

    /// Takes ASCIIDUMP and COMPUTEPERCENTILES.
    void setRunValues(
            const opalx::run::OptionValues& options,
            const opalx::run::RunContext& context) override;

    virtual void initialise(PartBunch_t* bunch) override;

    /**
     * @brief A TYPE SPATIAL monitor writes its rows: one H5 step per turn number that has rows,
     *        also if the reference never passed.
     */
    virtual void goOffline() override;

    virtual ElementType getType() const override;

    virtual void getFieldExtent(double& zBegin, double& zEnd) const override;

    void setCollectionType(CollectionType type);

    /// @brief Count only passages at @p min <= x <= @p max (m) in the monitor's frame.
    void setRange(double min, double max);

    /**
     * @brief With a finite range: x from its start to its end and y within the reach, the box
     *        of the element lookup; nothing is deleted there. Without one: empty, the box is the
     *        one of every element.
     */
    std::optional<ApertureShape> getFieldMapRange() const override;

    /// @brief 0: a monitor has no field, so any time step resolves it
    ///        (BunchReference::checkElementLengths()).
    virtual int getRequiredNumberOfTimeSteps() const override;

private:
    /**
     * @brief passedFraction() of the segment from @p a to @p b, or -1 if the point where it
     *        passes the plane has x < @p min or x > @p max.
     */
    KOKKOS_INLINE_FUNCTION static double passedInRange(
            const Vector_t<double, 3>& a, const Vector_t<double, 3>& b, double min, double max) {
        const double f = passedFraction(a, b);
        if (f < 0.0) return f;
        const double x = a(0) + f * (b(0) - a(0));
        return x < min || x > max ? -1.0 : f;
    }

    /**
     * @brief Add a row for each particle of the first beam, in the frame at the point @p refR
     *        with its z axis along @p refP (both in the monitor's frame), at the time @p time
     *        (s) when the reference passed the plane.
     *
     * The particles are at the end of the step, the bunch time; each goes back along its
     * momentum by c (bunch time - @p time) beta. The momenta stay in the bunch frame. Each row
     * carries the turn count of the first beam.
     */
    void driftToCorrectPositionAndSave(
            const Vector_t<double, 3>& refR, const Vector_t<double, 3>& refP, double time);

    Monitor& operator=(const Monitor&) = delete;

    std::string filename_m; /**< The name of the output file */
    CollectionType type_m;
    /// How often the reference was recorded; a TYPE TEMPORAL monitor appends to its file after
    /// the first time.
    unsigned int numPassages_m;

    /// Start of the range along x in which a passage counts (m); -infinity: no limit.
    double rangeMin_m = -std::numeric_limits<double>::infinity();
    /// End of the range along x in which a passage counts (m); +infinity: no limit.
    double rangeMax_m = std::numeric_limits<double>::infinity();

    // Run values, see setRunValues(); the defaults are those of a fresh run without OPTION.
    bool asciiDump_m          = false;
    bool computePercentiles_m = false;

    std::unique_ptr<LossDataSink> lossDs_m;

    static const double halfLength_s;
};

inline void Monitor::setCollectionType(CollectionType type) { type_m = type; }

inline void Monitor::setRange(double min, double max) {
    rangeMin_m = min;
    rangeMax_m = max;
}

inline int Monitor::getRequiredNumberOfTimeSteps() const { return 0; }

#endif  // OPALX_Monitor_HH
