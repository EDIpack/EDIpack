# reSet compiler to MPI is required 
FIND_PACKAGE(MPI REQUIRED COMPONENTS Fortran)
IF(MPI_Fortran_FOUND)
  SET(CMAKE_Fortran_COMPILER ${MPI_Fortran_COMPILER})
  MESSAGE(STATUS "${Yellow}Set Fortran compiler FC to ${ColourReset}${CMAKE_Fortran_COMPILER}, ID=${CMAKE_Fortran_COMPILER_ID}")
ELSE()
  MESSAGE(FATAL_ERROR "MPI Found but No MPI-Fortran compiler can be determined.")
ENDIF()
