// Original ASTRA one-dimensional travelling-wave field tables.
#ifndef OPALX_ASTRA_TW_H
#define OPALX_ASTRA_TW_H

#include <Kokkos_Core.hpp>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <vector>
#include "Fields/AstraSlope.h"
#include "Physics/Physics.h"
#include "Utilities/GeneralOpalException.h"

namespace opalx {
    /// Linear radial expansion for complete three-cell periods, using SI coordinates.
    /// Each instance owns its smoothing and RF phase convention, independent of the
    /// shared Fourier map cache. The two views are read-only after construction.
    /// Retuning uses the same normalized samples and slopes and replaces both views.
    class AstraTW {
    public:
        struct Node {
            double z, f, d, q, dq;
        };

        /// Local z=0 is the start of the periodic body. The header gives the two
        /// body knots a,b in file coordinates. Outside the body only f,d contribute.
        struct Domain {
            double a, period, bodyLength, end, omega;

            template <class Table, class Vec>
            KOKKOS_INLINE_FUNCTION void add(
                    const Table& table, const Vec& r, Vec& e, Vec& b, double cosine,
                    double minusSine) const {
                const double z = r(2);
                if (z < -a || z >= end) return;
                const bool body = z >= 0 && z < bodyLength;
                const double x  = a
                                 + (body ? z - period * Kokkos::floor(z / period)
                                         : (z < 0 ? z : z - bodyLength + period));
                int lo = 0, hi = table.extent_int(0) - 1;
                while (hi - lo > 1) {
                    const int mid = (lo + hi) / 2;
                    if (table(mid).z > x)
                        hi = mid;
                    else
                        lo = mid;
                }
                const auto& l   = table(lo);
                const auto& h   = table(hi);
                const double u  = (x - l.z) / (h.z - l.z);
                const double f  = l.f + u * (h.f - l.f);
                const double d  = l.d + u * (h.d - l.d);
                const double q  = body ? l.q + u * (h.q - l.q) : 0.;
                const double dq = body ? l.dq + u * (h.dq - l.dq) : 0.;
                const double er = -0.5 * (cosine * d + minusSine * dq);
                const double bt =
                        0.5 * omega / (Physics::c * Physics::c) * (minusSine * f - cosine * q);
                e(0) += r(0) * er;
                e(1) += r(1) * er;
                e(2) += cosine * f + minusSine * q;
                b(0) -= r(1) * bt;
                b(1) += r(0) * bt;
            }
        };

        Domain domain;
        Kokkos::View<Node*> device;
        Kokkos::View<Node*, Kokkos::HostSpace> host;

        /// Read the native four-number header and (z, Ez) samples on each rank.
        AstraTW(const std::string& path, double omega, int cells, double mode, int passes) {
            auto fail = [&](const std::string& reason) {
                throw GeneralOpalException("AstraTW", path + ": " + reason);
            };
            if (!std::isfinite(omega) || omega <= 0 || !std::isfinite(mode)
                || std::abs(mode - 1. / 3.) > 1.e-10 || cells < 4 || (cells - 1) % 3 || passes < 0)
                fail("require positive FREQ, MODE=1/3, NUMCELLS=3n+1 and nonnegative ASTRASMOOTH");
            std::ifstream in(path);
            double a, b, numerator, denominator;
            if (!(in >> a >> b >> numerator >> denominator) || !(a > 0 && b > a) || numerator != 1
                || denominator != 3)
                fail("expected ASTRA TW header: z1 z2 1 3");
            std::vector<Node> rows;
            std::string line;
            std::getline(in, line);
            if (line.find_first_not_of(" \t\r") != std::string::npos) fail("invalid header");
            while (std::getline(in, line)) {
                if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
                std::istringstream stream(line);
                Node v{};
                std::string extra;
                if (!(stream >> v.z >> v.f) || stream >> extra || !std::isfinite(v.z)
                    || !std::isfinite(v.f) || (!rows.empty() && v.z <= rows.back().z))
                    fail("expected finite, strictly increasing z and one field value per line");
                rows.push_back(v);
            }
            const int n = static_cast<int>(rows.size());
            if (n < 5 || rows.front().z != 0 || rows.back().z <= b)
                fail("require at least five points starting at zero and enclosing the body");
            auto index = [&](double z) {
                auto it = std::find_if(rows.begin(), rows.end(), [z](const Node& v) {
                    return v.z == z;
                });
                if (it == rows.end()) fail("each body marker must coincide with a map knot");
                return static_cast<int>(it - rows.begin());
            };
            first_m             = index(a);
            last_m              = index(b);
            const double p      = b - a;
            const double length = p * ((cells - 1) / 3);
            domain              = {a, p, length, length + rows.back().z - b, omega};

            if (!std::isfinite(domain.end)) fail("non-finite longitudinal extent");

            std::vector<double> tmp(n);
            for (int pass = 0; pass < passes; ++pass) {
                for (int i = 1; i < n - 1; ++i) {
                    const auto& l  = rows[i - 1];
                    const auto& h  = rows[i + 1];
                    const double u = (rows[i].z - l.z) / (h.z - l.z);
                    tmp[i]         = (1 - u) * l.f + u * h.f;
                }
                for (int i = 1; i < n - 1; ++i)
                    rows[i].f = tmp[i];
            }
            double peak = 0;
            for (const auto& v : rows)
                peak = std::max(peak, std::abs(v.f));
            if (!(peak > 0) || !std::isfinite(peak)) fail("zero or non-finite peak field");
            for (auto& v : rows)
                v.f /= peak;
            for (int i = 0; i < n - 1; ++i)
                tmp[i] = (rows[i + 1].f - rows[i].f) / (rows[i + 1].z - rows[i].z);
            for (int i = 1; i < n - 1; ++i)
                rows[i].d = .5 * (tmp[i - 1] + tmp[i]);
            rows.front().d = .5 * (tmp[0] + astraGhostSlope(rows, tmp, 0, 1));
            rows.back().d  = .5 * (tmp[n - 2] + astraGhostSlope(rows, tmp, n - 2, -1));

            buildTable(rows, path);
        }

        /// Retune an initialised table without rereading or smoothing the map again.
        AstraTW(const AstraTW& source, double omega)
            : domain(source.domain), first_m(source.first_m), last_m(source.last_m) {
            domain.omega      = omega;
            const auto* knots = source.host.data();
            std::vector<Node> rows(knots, knots + source.host.extent(0));
            buildTable(rows, "frequency update");
        }

    private:
        int first_m, last_m;

        void buildTable(std::vector<Node>& rows, const std::string& context) {
            const int n    = static_cast<int>(rows.size());
            const double a = domain.a, p = domain.period;
            const double theta = domain.omega * p / (3 * Physics::c);
            if (domain.omega <= 0 || !std::isfinite(theta) || std::abs(std::sin(theta)) < 1.e-12)
                throw GeneralOpalException(
                        "AstraTW", context + ": invalid frequency or singular cell phase");

            // Interpolate the shifted *derivative* as well as the amplitude at each
            // original knot. Interpolating the shifted copy at runtime differs.
            const double c = std::cos(theta), s = std::sin(theta);
            for (int i = first_m; i <= last_m; ++i) {
                const double x = a + std::fmod(rows[i].z - a + p / 3, p);
                const auto it  = std::lower_bound(
                        rows.begin() + first_m + 1, rows.begin() + last_m, x,
                        [](const Node& v, double val) {
                            return v.z < val;
                        });
                const auto& l  = *(it - 1);
                const double u = (x - l.z) / (it->z - l.z);
                rows[i].q      = (l.f + u * (it->f - l.f) - c * rows[i].f) / s;
                rows[i].dq     = (l.d + u * (it->d - l.d) - c * rows[i].d) / s;
            }
            for (const auto& v : rows)
                if (!std::isfinite(v.f) || !std::isfinite(v.d) || !std::isfinite(v.q)
                    || !std::isfinite(v.dq))
                    throw GeneralOpalException(
                            "AstraTW",
                            context + ": non-finite field or derivative in reconstructed table");

            host = decltype(host)("ASTRA TW host knots", n);
            for (int i = 0; i < n; ++i)
                host(i) = rows[i];
            device = decltype(device)("ASTRA TW knots", n);
            Kokkos::deep_copy(device, host);
        }
    };
}  // namespace opalx
#endif
