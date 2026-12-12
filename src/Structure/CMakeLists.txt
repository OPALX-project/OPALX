set (_SRCS
  LinearTransferMap.cpp
  Beam.cpp
  EmissionSource.cpp
  BoundingBox.cpp
  BoundaryGeometry.cpp
  CheckpointFile.cpp
  BinConfigWriter.cpp
  DirichletPlaneWriter.cpp
  DataSink.cpp
  ElementPositionWriter.cpp
  FieldSolverCmd.cpp
  BinningCmd.cpp
  H5FileSpace.cpp
  H5PartWrapper.cpp
  H5PartWrapperForPT.cpp
  H5BeamBeamDiagnosticsWriter.cpp
  MonitorStatisticsWriter.cpp
  IpplInfoWrapper.cpp
  H5Writer.cpp
  MeshGenerator.cpp       
  LBalWriter.cpp
  LossDataSink.cpp        
  StatBaseWriter.cpp
  StatWriter.cpp
  SDDSColumn.cpp
  SDDSColumnSet.cpp
  SDDSWriter.cpp
  PeakFinder.cpp
)

set (HDRS
    Beam.h
    EmissionSource.h
    BoundaryGeometry.h
    CheckpointFile.h
    BoundingBox.h
    BinConfigWriter.h
    DirichletPlaneWriter.h
    DataSink.h
    ElementPositionWriter.h
    FieldSolverCmd.h
    BinningCmd.h
    H5PartWrapperForPT.h
    H5BeamBeamDiagnosticsWriter.h
    H5PartWrapper.h
    IpplInfoWrapper.h
    MonitorStatisticsWriter.h
    H5Writer.h
    MeshGenerator.h
    LBalWriter.h
    LinearTransferMap.h
    LossDataSink.h
    StatBaseWriter.h
    StatWriter.h
    SDDSColumn.h
    SDDSColumnSet.h
    SDDSWriter.h
    PeakFinder.h
)

if (UNIX AND NOT APPLE)
    # for Linux, BSD, Solaris, Minix
    list (APPEND _SRCS MemoryProfiler.cpp)
    list (APPEND HDRS MemoryProfiler.h)
endif()

target_include_directories(opalx PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

target_sources(opalx PRIVATE ${_SRCS})

install (FILES ${HDRS} DESTINATION "${CMAKE_INSTALL_PREFIX}/include/Structure")
