#include "Algorithms/ClosedOrbitInitialState.h"

#include <bit>
#include <cstdint>
#include <typeinfo>
#include "AbsBeamline/CyclotronSector.h"
#include "AbsBeamline/EndFieldModel/AsymmetricEnge.h"
#include "AbsBeamline/EndFieldModel/EndFieldModelManager.h"
#include "AbsBeamline/EndFieldModel/Enge.h"
#include "AbsBeamline/EndFieldModel/Tanh.h"
#include "AbsBeamline/Multipole.h"
#include "AbsBeamline/RBend.h"
#include "AbsBeamline/SBend.h"
#include "AbsBeamline/ScalingFFAMagnet.h"
#include "Beamlines/FlaggedBeamline.h"

/** Collision-free encoding of native COF input values, not runtime caches.
 * Kept beside the launch handoff so both INITIALORBIT and MOMENTS use one policy.
 * A new COF-supported field model must add its complete configuration here.
 */
struct LatticeConfiguration {
    std::string values;
    std::vector<std::shared_ptr<const void>> tokens;

    void word(std::uint64_t value) {
        for (unsigned shift = 0; shift < 64; shift += 8)
            values.push_back(static_cast<char>((value >> shift) & 0xff));
    }
    void real(double value) { word(std::bit_cast<std::uint64_t>(value == 0 ? 0. : value)); }
    void text(const std::string& value) {
        word(value.size());
        values += value;
    }
    template <class View>
    void coefficients(const View& device) {
        const auto host = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), device);
        word(host.extent(0));
        for (std::size_t i = 0; i < host.extent(0); ++i)
            real(host(i));
    }
    void frame(const CoordinateSystemTrafo& transform) {
        const auto origin   = transform.getOrigin();
        const auto rotation = transform.getRotationMatrix();
        for (unsigned i = 0; i < 3; ++i) {
            real(origin(i));
            for (unsigned j = 0; j < 3; ++j)
                real(rotation(i, j));
        }
    }
    void enge(const endfieldmodel::EngeConfig& config) {
        real(config.x0_m);
        real(config.lambda_m);
        coefficients(config.a_m);
    }
    void endField(const endfieldmodel::EndFieldModel* model) {
        word(model != nullptr);
        if (!model) return;
        // Do not use print(): its descriptions need not contain every parameter.
        text(typeid(*model).name());
        if (const auto* engeModel = dynamic_cast<const endfieldmodel::Enge*>(model)) {
            enge(engeModel->getConfig());
        } else if (
                const auto* asymmetric =
                        dynamic_cast<const endfieldmodel::AsymmetricEnge*>(model)) {
            const auto config = asymmetric->getConfig();
            enge(config.engeStart_m);
            enge(config.engeEnd_m);
        } else if (const auto* tanhModel = dynamic_cast<const endfieldmodel::Tanh*>(model)) {
            real(tanhModel->getX0());
            real(tanhModel->getLambda());
        } else {
            throw OpalException("COF lattice", "Unsupported end-field configuration comparison.");
        }
    }
    template <class Bend>
    void bend(const Bend& magnet) {
        real(magnet.gap_m);
        real(magnet.fringeIntegral_m);
        real(magnet.designEnergy_m);
        word(magnet.designEnergyChangeable_m);
        coefficients(magnet.normalComponentsHost_m);
        coefficients(magnet.skewComponentsHost_m);
    }
    void profile(const RBendProfile::Profile& p) {
        word(p.order);
        real(p.begin);
        real(p.origin);
        real(p.end);
        for (double value : p.coefficients)
            real(value);
    }
    void element(const ElementBase& e) {
        text(e.getName());
        text(typeid(e).name());
        word(static_cast<unsigned>(e.getType()));
        // Membership is assigned to occurrence clones during ring preparation;
        // it is not a physical input and can differ after an equal redeclaration.
        // The root sequence topology is compared separately in capture().
        const auto& g = e.getGeometry();
        word(static_cast<unsigned>(g.kind()));
        for (double value :
             {g.getElementLength(), g.getStartZ(), g.getCurvature(), g.getBendAngle(),
              g.getEntranceAngle(), g.getExitAngle()})
            real(value);
        word(g.hasPoleFaceAngles());
        frame(e.getCSTrafoGlobal2Local());
        frame(e.getMisalignment());
        word(e.isPositioned());
        word(e.elemedgeSet_m);
        if (e.elemedgeSet_m) real(e.elementPosition_m);
        real(e.getRotationAboutZ());
        const auto aperture = e.getAperture();
        word(static_cast<unsigned>(aperture.first));
        word(aperture.second.size());
        for (double value : aperture.second)
            real(value);
        word(e.getFlagDeleteOnTransverseExit());

        if (const auto* line = dynamic_cast<const FlaggedBeamline*>(&e)) {
            const auto origin = line->getOrigin3D();
            for (unsigned i = 0; i < 3; ++i)
                real(origin(i));
            frame(CoordinateSystemTrafo(Vector_t<double, 3>(0), line->getInitialDirection()));
            word(line->getRelativeFlag());
            word(line->size());
            for (const auto& member : *line) {
                word(member.getReflectionFlag());
                const auto* child = member.getElement();
                word(child != nullptr);
                if (child) element(*child);
            }
            return;
        }
        switch (e.getType()) {
            case ElementType::DRIFT:
            case ElementType::MARKER:
            case ElementType::MONITOR:
            case ElementType::PROBE:
                break;  // Passive diagnostics do not affect the COF magnetic transport.
            case ElementType::MULTIPOLE: {
                const auto& magnet = dynamic_cast<const Multipole&>(e);
                word(magnet.getMaxNormalComponentIndex());
                for (std::size_t i = 0; i < magnet.getMaxNormalComponentIndex(); ++i)
                    real(magnet.getNormalComponent(static_cast<int>(i)));
                word(magnet.getMaxSkewComponentIndex());
                for (std::size_t i = 0; i < magnet.getMaxSkewComponentIndex(); ++i)
                    real(magnet.getSkewComponent(static_cast<int>(i)));
                break;
            }
            case ElementType::SBEND:
                bend(dynamic_cast<const SBend&>(e));
                break;
            case ElementType::RBEND: {
                const auto& magnet = dynamic_cast<const RBend&>(e);
                bend(magnet);
                real(magnet.referenceMomentum_m);
                real(magnet.fieldScale_m);
                real(magnet.placementLength_m);
                const auto& p = magnet.profile_m;
                word(p.enabled);
                real(p.length);
                real(p.gap);
                real(p.amplitude);
                profile(p.entrance);
                profile(p.exit);
                break;
            }
            case ElementType::SCALINGFFAMAGNET: {
                const auto& magnet = dynamic_cast<const ScalingFFAMagnet&>(e);
                const auto config  = magnet.getConfig();
                word(config.maxOrder_m);
                for (double value :
                     {config.tanDelta_m, config.r0_m, config.rMin_m, config.rMax_m,
                      config.phiStart_m, config.azimuthalExtent_m, config.verticalExtent_m,
                      config.k_m, config.Bz_m})
                    real(value);
                for (double value : config.dfCoefficients_m)
                    real(value);
                endField(magnet.getEndField().get());
                const auto name = magnet.getEndFieldName();
                text(name);
                if (!name.empty())
                    endField(
                            endfieldmodel::EndFieldModelManager::getEFMManager()
                                    ->getEndFieldModel(name)
                                    .get());
                break;
            }
            case ElementType::CYCLOTRONSECTOR: {
                const auto& magnet = dynamic_cast<const CyclotronSector&>(e);
                // Map storage is immutable and shared across occurrence clones. The
                // snapshot pins a plain-memory token, preventing address reuse even
                // after a COF rerun releases the old runtime. It owns no device grid.
                // A cached file edit alone changes neither COF nor TRACK fields.
                const auto token = magnet.map ? magnet.map->identity_m : nullptr;
                word(reinterpret_cast<std::uintptr_t>(token.get()));
                if (token) tokens.push_back(token);
                for (double value :
                     {magnet.radius, magnet.angle, magnet.vmin, magnet.vmax, magnet.scale})
                    real(value);
                word(magnet.hostCoils.extent(0));
                for (std::size_t i = 0; i < magnet.hostCoils.extent(0); ++i) {
                    const auto coil = magnet.hostCoils(i);
                    for (double value : {coil.rmin, coil.rmax, coil.bmax, coil.slope})
                        real(value);
                }
                break;
            }
            default:
                throw OpalException(
                        "COF lattice",
                        "Unsupported lattice configuration comparison: " + e.getName());
        }
    }
    static LatticeConfiguration capture(const Beamline& line) {
        LatticeConfiguration configuration;
        // RING versus LINE is an input property of the outer sequence, unlike
        // inherited member tags. Preserve it for INITIALORBIT as well as MOMENTS.
        configuration.word(static_cast<unsigned>(line.getBeamlineTopology()));
        configuration.element(line);
        return configuration;
    }
};

void ClosedOrbitInitialState::captureLattice(const Beamline& lattice) {
    auto configuration     = LatticeConfiguration::capture(lattice);
    latticeConfiguration_m = std::move(configuration.values);
    latticeTokens_m        = std::move(configuration.tokens);
}

void ClosedOrbitInitialState::validateLattice(const Beamline& lattice) const {
    if (latticeConfiguration_m.empty()
        || latticeConfiguration_m != LatticeConfiguration::capture(lattice).values)
        throw OpalException(
                "INITIALORBIT/MOMENTS",
                "The lattice changed after COF. Run a fresh COF and MATCH before TRACK/RUN.");
}
