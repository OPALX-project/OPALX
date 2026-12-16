#include "Algorithms/TransverseKvMatcher.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include "Physics/Physics.h"
#include "Utilities/OpalException.h"
#include "tps/Algebra/Matrix.h"

namespace opalx::maps {
    namespace {
        using Matrix              = TransverseKvMatcher::Matrix;
        using Host                = tps::Matrix<double>;
        constexpr double roundoff = 64 * std::numeric_limits<double>::epsilon();
        void require(bool value, const char* message) {
            if (!value) throw OpalException("TransverseKvMatcher", message);
        }
        Host host(const Matrix& a) {
            Host h(4, 4);
            for (unsigned i = 0; i < 4; ++i)
                for (unsigned j = 0; j < 4; ++j)
                    h(i, j) = a[i][j];
            return h;
        }
        Matrix derivative(const tps::Map<double>& map) {
            const auto j = map.jacobian(std::array<double, 4>{});
            Matrix result{};
            for (unsigned i = 0; i < 4; ++i)
                for (unsigned k = 0; k < 4; ++k)
                    result[i][k] = j(i, k);
            return result;
        }
        Matrix validated(const Matrix& sigma) {
            Matrix result{};
            for (unsigned i = 0; i < 4; ++i)
                require(std::isfinite(sigma[i][i]) && sigma[i][i] > 0,
                        "Covariance diagonal must be positive finite.");
            for (unsigned i = 0; i < 4; ++i)
                for (unsigned j = 0; j < 4; ++j) {
                    const double scale = std::sqrt(sigma[i][i]) * std::sqrt(sigma[j][j]);
                    require(std::isfinite(sigma[i][j])
                                    && std::abs(sigma[i][j] - sigma[j][i]) <= roundoff * scale,
                            "Covariance must be finite and symmetric.");
                    result[i][j] = .5 * sigma[i][j] + .5 * sigma[j][i];
                    if (i / 2 != j / 2) {
                        require(std::abs(result[i][j]) <= roundoff * scale,
                                "Coupled transverse covariance is not supported.");
                        result[i][j] = 0;
                    }
                }
            for (unsigned i : {0u, 2u}) {
                const double rho = result[i][i + 1] / std::sqrt(result[i][i])
                                   / std::sqrt(result[i + 1][i + 1]);
                require(std::isfinite(rho) && std::fma(-rho, rho, 1.) > 0,
                        "Covariance is not numerically SPD.");
            }
            return result;
        }
        double action(const Matrix& a, unsigned i) {
            const double scale  = std::sqrt(a[i][i]) * std::sqrt(a[i + 1][i + 1]);
            const double rho    = a[i][i + 1] / scale;
            const double result = scale * std::sqrt(std::fma(-rho, rho, 1.));
            require(std::isfinite(result) && result > 0, "Unrepresentable transverse emittance.");
            return result;
        }
        Matrix propagate(const Matrix& m, const Matrix& covariance) {
            const auto sigma = validated(covariance);
            Matrix factor{};
            for (unsigned i : {0u, 2u}) {
                factor[i][i]         = std::sqrt(sigma[i][i]);
                factor[i + 1][i]     = sigma[i + 1][i] / factor[i][i];
                factor[i + 1][i + 1] = action(sigma, i) / factor[i][i];
            }
            const auto w = host(m) * host(factor);
            Matrix result{};
            for (unsigned i = 0; i < 4; ++i)
                for (unsigned j = i; j < 4; ++j) {
                    double value = 0;
                    for (unsigned k = 0; k < 4; ++k)
                        value = std::fma(w(i, k), w(j, k), value);
                    result[i][j] = result[j][i] = value;
                }
            return validated(result);
        }
        double difference(const Matrix& a, const Matrix& b) {
            double error = 0;
            for (unsigned i = 0; i < 4; ++i)
                for (unsigned j = 0; j < 4; ++j)
                    error = std::hypot(
                            error, (a[i][j] - b[i][j]) / std::sqrt(b[i][i]) / std::sqrt(b[j][j]));
            require(std::isfinite(error), "Nonfinite covariance residual.");
            return error / 2;
        }
        tps::Map<double> map(
                const Matrix& m, const tps::PhaseSpaceChart& input,
                const tps::PhaseSpaceChart& output, const std::string& id) {
            tps::VpsMap<double> p(4, 4);
            for (unsigned i = 0; i < 4; ++i) {
                p[i] = tps::Tps<double>(1, 4);
                for (unsigned j = 0; j < 4; ++j) {
                    require(std::isfinite(m[i][j]), "Nonfinite transverse map.");
                    p[i][j + 1] = m[i][j];
                }
            }
            return tps::Map<double>(tps::MapContext(input, output, 1, {id}), std::move(p));
        }
        tps::PhaseSpaceChart transverse(tps::PhaseSpaceChart chart) {
            require(chart.coordinates.size() == 6 && chart.referenceMomentum.has_value(),
                    "Missing canonical source chart.");
            double fieldScale = 1, normal = 0;
            bool found = false;
            for (const auto& parameter : chart.parameters) {
                if (parameter.name.starts_with("kappa_B_"))
                    fieldScale = std::max(fieldScale, std::abs(parameter.value));
                if (parameter.name == "kappa_B_z") {
                    normal = parameter.value;
                    found  = true;
                }
            }
            require(found && std::abs(normal) <= roundoff * fieldScale,
                    "Normal magnetic field/coupling remains unsupported.");
            chart.name = "coasting KV transverse canonical perturbations";
            chart.coordinates.resize(4);
            chart.reference.resize(4);
            chart.canonicalPairs = {{0, 1}, {2, 3}};
            return chart;
        }
        void station(const LinearTransferMapReference& r, double momentum) {
            const double u = euclidean_norm(r.momentum);
            require(std::isfinite(u) && std::abs(u / momentum - 1) <= 1e-8,
                    "Coasting KV requires constant reference momentum.");
            require(std::abs(dot(r.xAxis, r.momentum)) / u <= 1e-12
                            && std::abs(dot(r.yAxis, r.momentum)) / u <= 1e-12
                            && dot(r.sAxis, r.momentum) > 0,
                    "Coasting KV requires reference-aligned forward sections.");
        }
        tps::Map<double> external(
                const LinearTransferMapDraft& draft, const tps::PhaseSpaceChart& in,
                const tps::PhaseSpaceChart& out, double momentum, const std::string& id) {
            station(draft.entrance, momentum);
            station(draft.exit, momentum);
            const double ui = euclidean_norm(draft.entrance.momentum),
                         uo = euclidean_norm(draft.exit.momentum);
            double scale    = 1;
            for (unsigned i = 0; i < 4; ++i)
                for (unsigned j = 0; j < 4; ++j)
                    scale = std::max(scale, std::abs(draft.matrix(i, j)));
            Matrix matrix{};
            for (unsigned i = 0; i < 4; ++i) {
                require(std::abs(draft.matrix(i, 4)) <= roundoff * scale,
                        "Arrival-time-dependent transverse map is unsupported.");
                for (unsigned j = 0; j < 4; ++j) {
                    const double value = draft.matrix(i, j);
                    require(std::isfinite(value), "Nonfinite external map.");
                    if (i / 2 != j / 2)
                        require(std::abs(value) <= roundoff * scale,
                                "Coupled transverse external map is unsupported.");
                    else
                        matrix[i][j] = value * (i % 2 ? uo : 1) / (j % 2 ? ui : 1);
                }
            }
            return map(matrix, in, out, id);
        }
        Matrix twissUpdate(
                const Matrix& old, const Matrix& target, const std::array<double, 2>& eps,
                double weight) {
            Matrix result{};
            for (unsigned plane = 0; plane < 2; ++plane) {
                const unsigned i = 2 * plane;
                const double beta =
                        std::lerp(old[i][i] / eps[plane], target[i][i] / eps[plane], weight);
                const double alpha = std::lerp(
                        -old[i][i + 1] / eps[plane], -target[i][i + 1] / eps[plane], weight);
                result[i][i]     = eps[plane] * beta;
                result[i][i + 1] = result[i + 1][i] = -eps[plane] * alpha;
                result[i + 1][i + 1]                = eps[plane] * (1 + alpha * alpha) / beta;
            }
            return validated(result);
        }
        void validCurrent(double current) {
            require(std::isfinite(current) && current >= 0,
                    "KV current must be a nonnegative finite magnitude.");
        }
    }  // namespace

    TransverseKvMatcher::TransverseKvMatcher(
            const SpaceChargeTransportPlan& plan, const std::string& boundary)
        : momentum_m(
                  *plan.entrance().chart(SpaceChargeChart::CommonTimeCanonical).referenceMomentum),
          boundaryId_m(boundary) {
        require(!boundary.empty() && !plan.slices().empty(),
                "A nonempty plan and explicit periodic boundary are required.");
        const double charge = std::abs(plan.entrance().chargeE()), mass = plan.entrance().massEV();
        require(charge > 0, "Coasting KV requires a charged species.");
        perveancePerAmp_m = 2 * charge / (4 * Physics::pi * Physics::epsilon_0 * mass * Physics::c)
                            / momentum_m / momentum_m / momentum_m;
        require(std::isfinite(perveancePerAmp_m) && perveancePerAmp_m > 0,
                "Unrepresentable KV perveance normalization.");
        std::optional<tps::Map<double>> product;
        for (unsigned n = 0; n < plan.slices().size(); ++n) {
            const auto& slice = plan.slices()[n];
            const auto in     = transverse(slice.left.context().input());
            const auto middle = transverse(slice.left.context().output());
            const auto out    = transverse(slice.right.context().output());
            const auto id     = plan.id() + "/coasting:" + boundary + "/" + std::to_string(n);
            auto left         = external(slice.leftExternal, in, middle, momentum_m, id + "/left");
            auto right    = external(slice.rightExternal, middle, out, momentum_m, id + "/right");
            auto interval = tps::compose(right, left, 1);
            product       = product ? tps::compose(interval, *product, 1) : std::move(interval);
            slices_m.push_back(
                    {std::move(left), std::move(right), middle, slice.integrationLength});
        }
        zeroCurrentMatrix_m = derivative(*product);
    }

    TransverseKvMatcher::Pass TransverseKvMatcher::transport(
            const Matrix& input, double current) const {
        validCurrent(current);
        auto covariance = validated(input);
        const double k  = current * perveancePerAmp_m;
        require(std::isfinite(k) && (current == 0 || k > 0), "Unrepresentable KV perveance.");
        std::optional<tps::Map<double>> product;
        for (unsigned n = 0; n < slices_m.size(); ++n) {
            const auto& slice = slices_m[n];
            covariance        = propagate(derivative(slice.left), covariance);
            const double x = std::sqrt(covariance[0][0]), y = std::sqrt(covariance[2][2]);
            Matrix shear{};
            for (unsigned i = 0; i < 4; ++i)
                shear[i][i] = 1;
            shear[1][0] = slice.length * momentum_m * k / (2 * x * (x + y));
            shear[3][2] = slice.length * momentum_m * k / (2 * y * (x + y));
            auto kick =
                    map(shear, slice.midpoint, slice.midpoint,
                        slice.left.context().segments()[0] + "/kv-kick");
            covariance    = propagate(shear, covariance);
            covariance    = propagate(derivative(slice.right), covariance);
            auto interval = tps::compose(slice.right, tps::compose(kick, slice.left, 1), 1);
            product       = product ? tps::compose(interval, *product, 1) : std::move(interval);
        }
        return {covariance, std::move(*product)};
    }

    MatchedCovariance::Result TransverseKvMatcher::linearMatch(
            const Matrix& matrix, const std::array<double, 2>& eps,
            const MatchedCovariance::Settings& settings) const {
        const double x = std::acos(std::clamp((matrix[0][0] + matrix[1][1]) / 2, -1., 1.));
        const double y = std::acos(std::clamp((matrix[2][2] + matrix[3][3]) / 2, -1., 1.));
        auto sorted    = eps;
        if (y < x) std::swap(sorted[0], sorted[1]);
        auto result = MatchedCovariance::computeCanonical(
                matrix, sorted, {1, momentum_m, 1, momentum_m}, settings);
        if (y < x) {
            std::swap(result.tunes[0], result.tunes[1]);
            std::swap(result.emittances[0], result.emittances[1]);
        }
        return result;
    }

    TransverseKvMatcher::Result TransverseKvMatcher::match(
            double current, const std::array<double, 2>& eps, const Settings& settings,
            const std::optional<Matrix>& initial) const {
        validCurrent(current);
        require(settings.maximumIterations > 0 && std::isfinite(settings.damping)
                        && settings.damping > 0 && settings.damping <= 1,
                "Invalid KV iteration limit or damping.");
        for (double value : {settings.periodicTolerance, settings.updateTolerance})
            require(std::isfinite(value) && value > 0 && value < 1,
                    "Invalid KV convergence tolerance.");
        for (double value : eps)
            require(std::isfinite(value) && value > 0, "Invalid normalized KV emittance.");
        Result result;
        Matrix covariance{};
        if (initial) {
            covariance = validated(*initial);
            for (unsigned plane = 0; plane < 2; ++plane) {
                const unsigned i    = 2 * plane;
                const double factor = eps[plane] / action(covariance, i);
                for (unsigned j = i; j < i + 2; ++j)
                    for (unsigned k = i; k < i + 2; ++k)
                        covariance[j][k] *= factor;
            }
            covariance = validated(covariance);
        }
        try {
            // Also validates all linear settings when an explicit seed is supplied.
            const auto zero = linearMatch(zeroCurrentMatrix_m, eps, settings.linear);
            if (!initial) covariance = zero.covariance;
            for (std::size_t n = 0; n < settings.maximumIterations; ++n) {
                auto pass = transport(covariance, current);
                ++result.transportEvaluations;
                const auto matched = linearMatch(derivative(pass.polynomial), eps, settings.linear);
                const double periodic = difference(pass.covariance, covariance);
                const double update   = difference(matched.covariance, covariance);
                result.iterations.push_back({n, periodic, update});
                if (periodic <= settings.periodicTolerance && update <= settings.updateTolerance) {
                    auto fresh = transport(covariance, current);
                    ++result.transportEvaluations;
                    const auto freshMatch =
                            linearMatch(derivative(fresh.polynomial), eps, settings.linear);
                    const double verified       = difference(fresh.covariance, covariance);
                    const double verifiedUpdate = difference(freshMatch.covariance, covariance);
                    if (verified <= settings.periodicTolerance
                        && verifiedUpdate <= settings.updateTolerance) {
                        result.status = Status::Converged;
                        result.solution.emplace(
                                Solution{
                                        covariance, std::move(fresh.polynomial), freshMatch.tunes,
                                        verified, verifiedUpdate, freshMatch});
                        result.message =
                                "Fresh transverse KV pass satisfies periodicity and frozen-map "
                                "consistency.";
                        return result;
                    }
                }
                covariance = twissUpdate(covariance, matched.covariance, eps, settings.damping);
            }
            result.message = "KV iteration limit reached; no converged covariance published.";
        } catch (const OpalException& error) {
            result.status  = Status::RejectedMap;
            result.message = error.where() + ": " + error.what();
        }
        return result;
    }
}  // namespace opalx::maps
