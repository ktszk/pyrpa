# CMake scans Fortran module dependencies for each target architecture.
file(GLOB FMOD_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.f90")
set(FMOD_SOURCES ${FMOD_SOURCES} PARENT_SCOPE)
