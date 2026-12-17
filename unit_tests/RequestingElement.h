//
// A test-only element that requests a self field while the source bunch is near it.
//
#ifndef OPALX_UNIT_TESTS_REQUESTING_ELEMENT_H
#define OPALX_UNIT_TESTS_REQUESTING_ELEMENT_H

#include "AbsBeamline/ElementBase.h"
#include "PartBunch/PartBunch.h"
#include "SpaceCharge/SelfFieldRequest.h"

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace opalx::test {

    /**
     * @brief A box of length @p length along its local z axis, from z = 0 on, that asks for a
     *        self field.
     *
     * Its request mirrors the source about the plane through its middle, the local point
     * (0, 0, length / 2), and gives the field to the containers @c witnesses inside the box
     * |x|, |y| <= @c halfWidth, 0 <= z <= length, both taken into the lab with
     * SelfFieldQuery::labToElement. It records every query, and in apply(), which adds no
     * field, the positions of the particles in the frame OpalBeamline put them into.
     */
    class RequestingElement final : public ElementBase {
    public:
        using Vector = Vector_t<double, 3>;

        RequestingElement(
                const std::string& name, double length, std::vector<std::size_t> witnesses = {})
            : ElementBase(name), witnesses(std::move(witnesses)) {
            getGeometry().setElementLength(length);
        }

        void initialise(PartBunch_t*) override {}

        void getFieldExtent(double& zBegin, double& zEnd) const override {
            zBegin = 0.0;
            zEnd   = getGeometry().getElementLength();
        }

        bool requestsSelfField() const override { return true; }

        std::optional<opalx::spacecharge::SelfFieldRequest> selfFieldRequest(
                const SelfFieldQuery& query) override {
            queries.push_back(query);
            if (!returnsRequest) return std::nullopt;
            const double halfLength = 0.5 * getGeometry().getElementLength();
            opalx::spacecharge::SelfFieldRequest request;
            request.mirror = opalx::spacecharge::MirrorSource{
                    .pointLab = query.labToElement.transformFrom(Vector(0.0, 0.0, halfLength))};
            request.witnesses = witnesses;
            opalx::spacecharge::OrientedBox region;
            region.centre = request.mirror->pointLab;
            for (unsigned k = 0; k < 3; ++k) {
                Vector axis(0.0);
                axis(k)        = 1.0;
                region.axes[k] = query.labToElement.rotateFrom(axis);
            }
            region.half           = Vector(halfWidth, halfWidth, halfLength);
            request.witnessRegion = region;
            return request;
        }

        void apply(const std::shared_ptr<ParticleContainer_t>& pc, const StepTime&) override {
            const auto R =
                    Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), pc->R.getView());
            std::vector<Vector> positions(pc->getLocalNum());
            for (std::size_t i = 0; i < positions.size(); ++i)
                positions[i] = R(i);
            applied.emplace_back(pc.get(), std::move(positions));
        }

        /// Containers that receive the field; indices into the bunch.
        std::vector<std::size_t> witnesses;
        /// Transverse half width of the witness region [m].
        double halfWidth = 0.05;
        /// False: selfFieldRequest() records the query and returns std::nullopt.
        bool returnsRequest = true;

        std::vector<SelfFieldQuery> queries;
        /// Per apply() call: the container and its local particle positions there.
        std::vector<std::pair<const ParticleContainer_t*, std::vector<Vector>>> applied;
    };

}  // namespace opalx::test

#endif  // OPALX_UNIT_TESTS_REQUESTING_ELEMENT_H
