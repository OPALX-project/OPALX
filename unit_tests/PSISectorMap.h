#ifndef OPALX_UNIT_TESTS_PSI_SECTOR_MAP_H
#define OPALX_UNIT_TESTS_PSI_SECTOR_MAP_H

#include <fstream>
#include <functional>
#include <iomanip>
#include <string>

namespace opalx::test {

    /**
     * @brief Write a PSI sector map: nr radii from r0 in steps of dr [mm], nt angles from
     *        theta0 in steps of dtheta [deg], F(i, j) [kG]. The three blocks after F hold 7 kG,
     *        which the reader must ignore.
     */
    inline void writePSISectorMap(
            const std::string& path, int nr, int nt, double r0, double dr, double theta0,
            double dtheta, const std::function<double(int, int)>& field) {
        std::ofstream out(path);
        out << std::setprecision(17) << r0 << ' ' << dr << ' ' << theta0 << ' ' << dtheta << '\n';
        for (int i = 0; i < 13; ++i) {
            out << "header ";
        }
        out << nr << ' ' << nt
            << " a b c d e 2 a b c d 0.100000000E+01-0.100000000E+01 a b c d e f LREC= a b c d "
               "e\n";
        for (int i = 0; i < nr; ++i) {
            if (i) out << "a b c d e f\n";
            for (int block = 0; block < 4; ++block) {
                for (int j = 0; j < nt; ++j) {
                    out << (block == 0 ? field(i, j) : 7.0) << ' ';
                }
            }
            out << '\n';
        }
    }

}  // namespace opalx::test

#endif  // OPALX_UNIT_TESTS_PSI_SECTOR_MAP_H
