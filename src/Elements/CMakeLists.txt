# Input side: the element and time-dependence commands.
set (_INPUT_SRCS
    OpalAsymmetricEnge.cpp
    OpalBeamBeam.cpp
    OpalCavity.cpp
    OpalBox.cpp
    OpalCollimator.cpp
    OpalConstantEFieldCavity.cpp
    OpalConstantFocusing.cpp
    OpalCyclotronSector.cpp
    OpalTravelingWave.cpp
    OpalBend.cpp
    OpalDrift.cpp
    OpalEnge.cpp
    OpalFieldmapElement.cpp
    OpalElement.cpp
    OpalLaser.cpp
    OpalMonitor.cpp
    OpalMarker.cpp
    OpalMultipole.cpp
    OpalMultipoleT.cpp
    OpalProbe.cpp
    OpalQuadrupole.cpp
    OpalRBend.cpp
    OpalSBend.cpp
    OpalScalingFFAMagnet.cpp
    OpalSingleGap.cpp
    OpalSolenoid.cpp
    OpalPolynomialTimeDependence.cpp
    OpalSplineTimeDependence.cpp
    OpalSinusoidalTimeDependence.cpp
    OpalTanh.cpp
    OpalTrimCoil.cpp
    OpalVariableRFCavity.cpp
)

# Run side: the runtime beamline and the placement of its elements.
set (_RUN_SRCS
    OpalBeamline.cpp
    PlacementResolver.cpp
)

set (HDRS
    OpalBeamline.h
    PlacementResolver.h
    OpalAsymmetricEnge.h
    OpalBeamBeam.h
    OpalBend.h
    OpalCavity.h
    OpalBox.h
    OpalCollimator.h
    OpalConstantEFieldCavity.h
    OpalConstantFocusing.h
    OpalCyclotronSector.h
    OpalDrift.h
    OpalEnge.h
    OpalFieldmapElement.h
    OpalElement.h
    OpalMonitor.h
    OpalMarker.h
    OpalMultipole.h
    OpalMultipoleT.h
    OpalProbe.h
    OpalQuadrupole.h
    OpalRBend.h
    OpalSBend.h
    OpalScalingFFAMagnet.h
    OpalSingleGap.h
    OpalSolenoid.h
    OpalTravelingWave.h
    OpalLaser.h
    OpalPolynomialTimeDependence.h
    OpalSplineTimeDependence.h
    OpalSinusoidalTimeDependence.h
    OpalTanh.h
    OpalTrimCoil.h
    OpalVariableRFCavity.h
)

opalx_include_source_directory()

target_sources(opalx PRIVATE ${_INPUT_SRCS})
target_sources(opalx_run PRIVATE ${_RUN_SRCS})

install (FILES ${HDRS} DESTINATION "${CMAKE_INSTALL_PREFIX}/include/Elements")
