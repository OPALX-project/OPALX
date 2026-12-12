set (_SRCS
    Analytic3D/FieldTensor.cpp
    Analytic3D/CoastingKvAlgorithm.cpp
    AxisymmetricRZ/AnnularPoissonSolver.cpp
    AxisymmetricRZ/AxisymmetricRZAlgorithm.cpp
    SpaceChargeConfig.cpp
    SpaceChargeConfigBuilder.cpp
    SpaceChargeFactory.cpp
    SpaceChargeSolveContext.cpp
    )

set (HDRS
    SpaceChargeConfig.h
    SpaceChargeSolveContext.h
    )

set (_PRIVATE_HDRS
    BeamBeamFieldServices.h
    Analytic3D/FieldTensor.h
    Analytic3D/CoastingKvAlgorithm.h
    AxisymmetricRZ/AnnularPoissonSolver.h
    AxisymmetricRZ/AxisymmetricRZAlgorithm.h
    SpaceChargeAlgorithm.h
    SpaceChargeSolver.h
    SpaceChargeFrames.h
    SpaceChargeConfigBuilder.h
    SpaceChargeFactory.h
    )

target_include_directories(opalx PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

target_sources(opalx PRIVATE ${_SRCS} ${_PRIVATE_HDRS})

add_subdirectory (Poisson)
add_subdirectory (FFT2D5)
add_subdirectory (CartesianPIC3D)

install (FILES ${HDRS} DESTINATION "${CMAKE_INSTALL_PREFIX}/include/SpaceCharge")
install (FILES Analytic3D/FieldTensor.h
         DESTINATION "${CMAKE_INSTALL_PREFIX}/include/SpaceCharge/Analytic3D")
