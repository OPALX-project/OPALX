set (_SRCS
    AsymmetricEnge.cpp
    CompactVector.cpp
    EndFieldModelManager.cpp
    Enge.cpp
    Tanh.cpp
    )

set (_HDRS
    AsymmetricEnge.h
    CompactVector.h
    EndFieldModel.h
    EndFieldModelManager.h
    Enge.h
    Enge-inl.icc
    Tanh.h
    )

# Add local include directory
opalx_include_source_directory()

# Append sources to the main executable target
target_sources(opalx_run PRIVATE ${_SRCS})

# Optionally install headers
install(FILES ${_HDRS} DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/AbsBeamline/EndFieldModel)
