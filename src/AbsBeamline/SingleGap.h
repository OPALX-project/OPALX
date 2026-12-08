//
// Class SingleGap
//   The accelerating slit of a cyclotron cavity, modelled as a plane.
//
#ifndef OPALX_SingleGap_HH
#define OPALX_SingleGap_HH

#include "AbsBeamline/ElementBase.h"
#include "Physics/Physics.h"
#include "Steppers/BorisPusher.h"

#include <Kokkos_Core.hpp>
#include <Kokkos_DualView.hpp>

#include <cstddef>
#include <memory>
#include <optional>
#include <string>

/**
 * @class SingleGap
 * @brief SINGLEGAP: the accelerating slit of a cyclotron cavity, a plane that changes the
 *        momentum of each particle that passes it once.
 *
 * The plane is z = 0 of the element's frame, passed toward +z (ElementBase::hasPlanes()). x runs
 * along the gap and y is vertical. The voltage along the gap is V f(u) with u = (x - RMIN) /
 * (RMAX - RMIN) and the profile f read from a file (readProfile()); outside 0 <= u <= 1 the gap
 * does nothing. The gap has no vertical limit. A particle with charge number q and rest energy m
 * that passes the plane at the time t gets, with phi = omega t - phi0:
 * @code
 * gamma' = gamma + q V f(u) T cos(phi) / m,   T = sin(a) / a,   a = omega w / (2 c beta)
 * @endcode
 * p_x and p_y stay, p_z follows from gamma', and then (p_x, p_z) is turned by the angle
 * @code
 * -q f'(u) V / (RMAX - RMIN) sin(phi) / (2 pi omega) / (beta gamma m / c)
 * @endcode
 * The factor 1 / (2 pi) in the angle, and the transit time factor T missing from it, are kept on
 * purpose: they reproduce OPAL 2022.1.
 *
 * On a half drift of the Boris step the stored momentum is constant: it is the momentum of the
 * start of the step before the kick and the one of its end after it, while the real momentum turns
 * in the fields in between. So the gap first turns the stored momentum by the fields at the
 * particle over the time h from the moment it belongs to, to the passage, changes it as above, and
 * then turns the result back over -h (passGap()).
 *
 * The element is found by the element lookup in the box x from RMIN to RMAX, |y| up to its reach
 * and |z| up to w / 2 (getFieldMapRange(), getFieldExtent()); it deletes no particle there. The
 * element's origin can be metres away from the gap, at the centre of a cyclotron.
 */
class SingleGap : public FramelessElement {
public:
    /// @param name The element name.
    explicit SingleGap(const std::string& name);

    SingleGap();
    SingleGap(const SingleGap&);
    ~SingleGap() override;

    ElementType getType() const override;

    bool hasPlanes() const override { return true; }

    /**
     * @brief Change R and P of each particle of @p pc that passed the plane on @p path.
     *
     * The mass and the charge number are those of the container's reference particle. A
     * particle for which the change is impossible (passGap()) is marked as lost.
     * @return The local number of particles newly marked as lost.
     * @throws LogicalError if @p path has start views (RK4): the gap acts only on drifts.
     */
    size_t applyPlanes(
            const std::shared_ptr<ParticleContainer_t>& pc, const RigidTransform& toLocal,
            const StraightPath& path) override;

    /**
     * @brief Change @p end if the reference particle passed the plane on @p segment, which ends
     *        at @p end, with the same arithmetic as applyPlanes(). The stored momentum is the
     *        start momentum of @p segment; it belongs to the time segment.momentumAt gives.
     *
     * A segment whose end time is not after its start time (a step back in time) passes
     * unchanged. If @p record, a changed passage is written at message level 3 with the time and
     * the kinetic energy after the gap.
     * @throws OpalException naming the gap if the change is impossible.
     */
    bool applyPlanesOnHost(
            const PartData& particle, const track_reference::Segment& segment,
            track_reference::State& end, bool record) override;

    /// @brief Read the profile file (readProfile()).
    void initialise(PartBunch_t* bunch) override;

    /// @brief z from -w/2 to w/2.
    void getFieldExtent(double& zBegin, double& zEnd) const override;

    /// @brief x from RMIN to RMAX, y within the reach: the box of the element lookup.
    std::optional<ApertureShape> getFieldMapRange() const override;

    /// @brief 0: the gap is a plane, any time step resolves it.
    int getRequiredNumberOfTimeSteps() const override { return 0; }

    /// @brief Set the profile file, read by initialise().
    void setProfileFile(const std::string& file) { profileFile_m = file; }
    const std::string& getProfileFile() const { return profileFile_m; }

    /// @brief Set the peak voltage V (V).
    void setVoltage(double voltage) { voltage_m = voltage; }
    double getVoltage() const { return voltage_m; }

    /// @brief Set the angular frequency omega (rad/s).
    void setAngularFrequency(double omega) { omega_m = omega; }
    double getAngularFrequency() const { return omega_m; }

    /// @brief Set the phase phi0 (rad).
    void setPhase(double phase) { phase_m = phase; }
    double getPhase() const { return phase_m; }

    /// @brief Set the gap width w (m).
    void setGapWidth(double width) { width_m = width; }
    double getGapWidth() const { return width_m; }

    /// @brief Set the range of the profile along x, RMIN to RMAX (m).
    void setRange(double rmin, double rmax);
    double getRMin() const { return rmin_m; }
    double getRMax() const { return rmax_m; }

    /**
     * @brief Read a profile file: the number of points n (2 to 1e6), then n lines u, f, df/du.
     *
     * u must increase strictly from 0 to 1; all values must be finite; nothing may follow.
     * @return The points as rows (u, f, df/du), on the host and on the device.
     * @throws OpalException naming the file if it cannot be read or breaks one of the rules.
     */
    static Kokkos::DualView<double* [3]> readProfile(const std::string& file);

    /**
     * @brief The profile f and its slope df/du at @p u, by cubic Hermite interpolation between
     *        the points with the slopes given in the file.
     * @param profile Rows (u, f, df/du) as readProfile() gives them, host or device view.
     * @return false, with both outputs 0, if u is outside 0 <= u <= 1.
     */
    template <class Profile>
    KOKKOS_INLINE_FUNCTION static bool interpolate(
            const Profile& profile, double u, double& value, double& slope) {
        value = 0.0;
        slope = 0.0;
        if (!(u >= 0.0 && u <= 1.0)) return false;
        int low  = 0;
        int high = static_cast<int>(profile.extent(0)) - 1;
        while (high - low > 1) {
            const int middle = (low + high) / 2;
            if (u < profile(middle, 0)) {
                high = middle;
            } else {
                low = middle;
            }
        }
        const double du = profile(high, 0) - profile(low, 0);
        const double df = profile(high, 1) - profile(low, 1);
        const double s0 = profile(low, 2);
        const double s1 = profile(high, 2);
        const double c2 = 3.0 * df - du * (s1 + 2.0 * s0);
        const double c3 = -2.0 * df + du * (s1 + s0);
        const double t  = (u - profile(low, 0)) / du;
        value           = profile(low, 1) + t * du * s0 + t * t * c2 + t * t * t * c3;
        slope           = s0 + 2.0 * t / du * c2 + 3.0 * t * t / du * c3;
        return true;
    }

private:
    /// What passGap() did to a particle.
    enum class Passage { None, Changed, Impossible };

    /**
     * @brief The change of one particle on the straight segment from @p a to @p b (element frame,
     *        m), shared by applyPlanes() and applyPlanesOnHost().
     *
     * Passage::None if the segment does not pass the plane forward (passedFraction()), if it
     * passes outside 0 <= u <= 1, or if @p voltage is 0. Otherwise, with f the passed fraction,
     * the passing point c = a + f (b - a), the time endTime - (1 - f) duration and h = (f -
     * momentumAt) duration, the time from the moment @p stored belongs to, to the passage: p is
     * @p stored turned by @p E and @p B over h (BorisPusher::kick()), p' the change of the class
     * description of p, and p'' p' turned back over -h. If h or both fields are 0 there is no
     * turn, and p'' is p' bit for bit. Passage::Impossible if gamma' < 1, if no p_z is left, if a
     * value is not finite, or if p'_z <= 0. Passage::Changed sets @p end to c + (1 - f) duration
     * c_light p'' / gamma(p'') and @p momentum to p''.
     * @param E Electric field at the particle in the middle of the step (V/m), element frame.
     * @param B Magnetic field at the particle in the middle of the step (T), element frame.
     * @param stored Momentum stored on the segment (beta gamma), element frame.
     * @param momentumAt 0 if @p stored belongs to the start of the segment, 1 if to its end.
     * @param mass Rest energy (eV).
     * @param charge Charge number (units of e).
     * @param duration Time the segment lasts (s).
     * @param endTime Time at @p b (s).
     */
    template <class Profile>
    KOKKOS_INLINE_FUNCTION static Passage passGap(
            const Profile& profile, double voltage, double omega, double phase, double width,
            double rmin, double rmax, double mass, double charge, const Vector_t<double, 3>& a,
            const Vector_t<double, 3>& b, const Vector_t<double, 3>& stored,
            const Vector_t<double, 3>& E, const Vector_t<double, 3>& B, double momentumAt,
            double duration, double endTime, Vector_t<double, 3>& end,
            Vector_t<double, 3>& momentum) {
        const double f = passedFraction(a, b);
        if (f < 0.0) return Passage::None;
        const Vector_t<double, 3> c = a + f * (b - a);
        double shape = 0.0, slope = 0.0;
        if (!interpolate(profile, (c(0) - rmin) / (rmax - rmin), shape, slope) || voltage == 0.0)
            return Passage::None;

        // A kick by zero fields can turn -0 into +0; skip it to keep that case bit for bit.
        const double h  = (f - momentumAt) * duration;
        const bool turn = h != 0.0 && (dot(E, E) > 0.0 || dot(B, B) > 0.0);
        const BorisPusher pusher;
        Vector_t<double, 3> p = stored;
        if (turn) pusher.kick(c, p, E, B, h, mass, charge);

        const double phi       = omega * (endTime - (1.0 - f) * duration) - phase;
        const double p2        = dot(p, p);
        const double betaGamma = Kokkos::sqrt(p2);
        const double gamma     = Kokkos::sqrt(1.0 + p2);
        const double x         = omega * width / (2.0 * Physics::c * betaGamma / gamma);
        // sin(x)/x, with its series where the division loses digits.
        const double transit = Kokkos::abs(x) < 1e-8 ? 1.0 - x * x / 6.0 : Kokkos::sin(x) / x;
        const double newGamma =
                gamma + charge * voltage * shape * transit * Kokkos::cos(phi) / mass;
        const double longitudinal2 = newGamma * newGamma - 1.0 - p(0) * p(0) - p(1) * p(1);
        if (!(newGamma >= 1.0) || !(longitudinal2 > 0.0) || !Kokkos::isfinite(longitudinal2))
            return Passage::Impossible;
        const double longitudinal = Kokkos::sqrt(longitudinal2);
        const double rotation     = -charge * slope * voltage / (rmax - rmin) * Kokkos::sin(phi)
                                / (omega * Physics::two_pi) / (betaGamma * mass / Physics::c);
        momentum(0) = Kokkos::cos(rotation) * p(0) + Kokkos::sin(rotation) * longitudinal;
        momentum(1) = p(1);
        momentum(2) = -Kokkos::sin(rotation) * p(0) + Kokkos::cos(rotation) * longitudinal;
        if (!(momentum(2) > 0.0) || !Kokkos::isfinite(momentum(0))) return Passage::Impossible;
        double endGamma = newGamma;
        if (turn) {
            pusher.kick(c, momentum, E, B, -h, mass, charge);
            endGamma = Kokkos::sqrt(1.0 + dot(momentum, momentum));
        }
        end = c + ((1.0 - f) * duration * Physics::c / endGamma) * momentum;
        return Passage::Changed;
    }

    /// @throws LogicalError if initialise() has not read the profile.
    void requireProfile(const std::string& where) const;

    SingleGap& operator=(const SingleGap&) = delete;

    /// The profile file (FMAPFN), as given.
    std::string profileFile_m;
    /// Rows (u, f, df/du) of the profile; empty until initialise().
    Kokkos::DualView<double* [3]> profile_m;
    /// Peak voltage V (V).
    double voltage_m = 0.0;
    /// Angular frequency omega (rad/s).
    double omega_m = 0.0;
    /// Phase phi0 (rad).
    double phase_m = 0.0;
    /// Gap width w (m).
    double width_m = 0.0;
    /// Start of the profile along x (m).
    double rmin_m = 0.0;
    /// End of the profile along x (m).
    double rmax_m = 1.0;
};

#endif  // OPALX_SingleGap_HH
