#include "support/FiniteBunchTransport.h"
#include <optional>
#include <stdexcept>
#include <utility>
#include "Utilities/OpalException.h"
namespace opalx::maps {
    namespace {
        using Chart = SpaceChargeChart;
        void require(bool condition, const char* message) {
            if (!condition) throw OpalException("transportSpaceCharge", message);
        }
    }  // namespace
    SpaceChargeTransportResult transportSpaceCharge(
            const SpaceChargeTransportPlan& plan, const SpaceChargeMatrix& input,
            opalx::spacecharge::analytic3d::Profile profile, double charge,
            const opalx::spacecharge::analytic3d::IntegrationSettings& quadrature) {
        require(!plan.slices().empty(), "Empty transport plan.");
        auto covariance = plan.entrance().convertCovariance(
                input, Chart::CommonTimeCanonical, Chart::CommonTimeCanonical);
        std::vector<SpaceChargeTransportStep> steps;
        steps.reserve(plan.slices().size());
        std::optional<tps::Map<double>> product;
        try {
            for (std::size_t i = 0; i < plan.slices().size(); ++i) {
                const auto& slice   = plan.slices()[i];
                const auto midpoint = transportSpaceChargeCovariance(slice.left, covariance);
                auto kick           = makeSpaceChargeKick(
                        slice.midpoint, midpoint, Chart::CommonTimeCanonical, profile, charge,
                        slice.integrationLength,
                        plan.id() + "/slice:" + std::to_string(i) + "/kick", quadrature);
                const auto afterKick = transportSpaceChargeCovariance(kick.polynomial, midpoint);
                covariance           = transportSpaceChargeCovariance(slice.right, afterKick);
                auto interval =
                        tps::compose(slice.right, tps::compose(kick.polynomial, slice.left), 1);
                product = product ? tps::compose(interval, *product, 1) : std::move(interval);
                steps.push_back({midpoint, covariance, std::move(kick)});
            }
        } catch (const std::invalid_argument& error) {
            throw OpalException("transportSpaceCharge", error.what());
        }
        return {covariance, std::move(*product), std::move(steps)};
    }
}  // namespace opalx::maps
