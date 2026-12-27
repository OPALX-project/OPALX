/*

  Purpose: Convert ANSYS E & B-Field data into H5Block
  format for usage in OPAL.

  Usage: ascii2h5block efield.txt hfield.txt ehfout

  To visualize use Visit: https://wci.llnl.gov/codes/visit/

  Ch. Wang & A. Adelmann, 2011

  ToDo: make it more generic

  Modification by Chris van Herwaarden and Hui Zhang

  The first three rows of a field map that you wish to combine should look like this:

  int1 int2 int3
  int1 int2 int3
  int1 int2 int3

  the integers are the amount of steps (or different values) in x y and z

*/

#include <hdf5.h>
#include <array>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
    void check(herr_t result) {
        if (result < 0) throw std::runtime_error("Cannot write H5Block output");
    }

    void attribute(hid_t object, const char* name, const double* data, hsize_t size) {
        auto space = H5Screate_simple(1, &size, nullptr);
        auto attr  = H5Acreate2(object, name, H5T_NATIVE_DOUBLE, space, H5P_DEFAULT, H5P_DEFAULT);
        check(H5Awrite(attr, H5T_NATIVE_DOUBLE, data));
        check(H5Aclose(attr));
        check(H5Sclose(space));
    }

    // ANSYS E and H maps can have independent origins and spacings. IPPL's
    // standalone field writer currently requires one shared mesh.
    void convert(std::ifstream& input, hid_t block, const char* name) {
        std::string line;
        std::getline(input, line);
        int nx, ny, nz;
        if (!(input >> nx >> ny >> nz) || nx < 1 || ny < 1 || nz < 1)
            throw std::runtime_error("Expected a three-dimensional grid");
        std::getline(input, line);
        std::getline(input, line);
        hsize_t dims[] = {
                static_cast<hsize_t>(nz), static_cast<hsize_t>(ny), static_cast<hsize_t>(nx)};
        if (dims[0] > std::vector<double>().max_size() / dims[1] / dims[2])
            throw std::runtime_error("Field grid exceeds addressable memory");
        auto space  = H5Screate_simple(3, dims, nullptr);
        auto length = H5Sget_simple_extent_npoints(space);
        if (length <= 0) throw std::runtime_error("Invalid grid size");
        std::array<std::vector<double>, 3> data;
        for (auto& component : data)
            component.resize(length);
        std::array<double, 3> first{}, last{};
        // Input varies fastest along z. H5Block varies fastest along x.
        for (int x = 0; x < nx; ++x)
            for (int y = 0; y < ny; ++y)
                for (int z = 0; z < nz; ++z) {
                    const auto i = x + dims[2] * (y + dims[1] * z);
                    if (!(input >> last[0] >> last[1] >> last[2] >> data[0][i] >> data[1][i]
                          >> data[2][i]))
                        throw std::runtime_error("Incomplete field data");
                    if (i == 0) first = last;
                }
        auto field = H5Gcreate2(block, name, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
        for (int c = 0; c < 3; ++c) {
            auto d = H5Dcreate2(
                    field, std::to_string(c).c_str(), H5T_NATIVE_DOUBLE, space, H5P_DEFAULT,
                    H5P_DEFAULT, H5P_DEFAULT);
            check(H5Dwrite(d, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data[c].data()));
            check(H5Dclose(d));
        }
        double spacing[3];
        for (int d = 0; d < 3; ++d)
            spacing[d] = dims[2 - d] == 1 ? std::numeric_limits<double>::quiet_NaN()
                                          : (last[d] - first[d]) / (dims[2 - d] - 1);
        attribute(field, "__Origin__", first.data(), 3);
        attribute(field, "__Spacing__", spacing, 3);
        check(H5Gclose(field));
        check(H5Sclose(space));
    }
}  // namespace

int main(int argc, char** argv) try {
    if (argc != 4) throw std::runtime_error("Usage: ascii2h5block efield.txt hfield.txt ehfout");
    std::ifstream e(argv[1]), h(argv[2]);
    if ((*argv[1] && !e) || (*argv[2] && !h) || (!e && !h))
        throw std::runtime_error("Cannot open input field map");
    const auto path = std::string(argv[3]) + ".h5part";
    auto file       = H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
    auto step       = H5Gcreate2(file, "Step#0", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    auto block      = H5Gcreate2(step, "Block", H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
    if (e) convert(e, block, "Efield");
    if (h) convert(h, block, "Hfield");
    const double freq = 72.615e6;
    attribute(file, "Resonance Frequency(Hz)", &freq, 1);
    check(H5Gclose(block));
    check(H5Gclose(step));
    check(H5Fclose(file));
    return 0;
} catch (const std::exception& error) {
    std::cerr << error.what() << std::endl;
    return 1;
}
