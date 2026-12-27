message (STATUS "Configuring BandRF")

find_package(HDF5 REQUIRED COMPONENTS C)
add_executable(ascii2h5block ascii2h5block.cpp)
target_link_libraries(ascii2h5block PRIVATE HDF5::HDF5)
target_compile_features(ascii2h5block PRIVATE cxx_std_17)

install (
    TARGETS ascii2h5block
    RUNTIME DESTINATION "${CMAKE_INSTALL_PREFIX}/bin"
)
