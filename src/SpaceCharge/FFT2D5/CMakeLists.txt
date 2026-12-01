set (_SRCS
    FFT2D5Algorithm.cpp
    ReferencePath.cpp
    SlicePoisson.cpp
    SliceGrid.cpp
    LineDensity.cpp
    SlabMigration.cpp
    )

set (_PRIVATE_HDRS
    FFT2D5Algorithm.h
    ReferencePath.h
    SlicePoisson.h
    SliceKernels.h
    SliceGrid.h
    LineDensity.h
    SlabMigration.h
    )

target_sources(opalx_run PRIVATE ${_SRCS} ${_PRIVATE_HDRS})
