set (_SRCS
    FFT2D5Algorithm.cpp
    ReferencePath.cpp
    FFT2D5FieldStorage.cpp
    FFT2D5Poisson.cpp
    SlicePoisson.cpp
    SliceGrid.cpp
    LineDensity.cpp
    SlabMigration.cpp
    )

set (_PRIVATE_HDRS
    FFT2D5Algorithm.h
    FFT2D5Algorithm.hpp
    ReferencePath.h
    FFT2D5FieldStorage.h
    FFT2D5Poisson.h
    SlicePoisson.h
    SliceKernels.h
    SliceGrid.h
    LineDensity.h
    SlabMigration.h
    )

target_sources(opalx_run PRIVATE ${_SRCS} ${_PRIVATE_HDRS})
