cmake_minimum_required(VERSION 3.15)
project(${SKBUILD_PROJECT_NAME} LANGUAGES NONE)

# The C/C++/Fortran codes are built by their own makefiles (gcc + gfortran +
# FFTW 3 double and single; set FFTW_INCDIR/FFTW_LIBDIR if not in a default
# location). Build in a copy so the source tree stays clean.
set(SRC_COPY "${CMAKE_CURRENT_BINARY_DIR}/src")
file(COPY "${CMAKE_CURRENT_SOURCE_DIR}/bbp/src/" DESTINATION "${SRC_COPY}")

add_custom_target(bbp_src ALL
  COMMAND make clean
  COMMAND make
  WORKING_DIRECTORY "${SRC_COPY}"
  VERBATIM)

set(DEST "${SKBUILD_PLATLIB_DIR}/bbp")

install(DIRECTORY bbp/ DESTINATION "${DEST}" USE_SOURCE_PERMISSIONS
  PATTERN "src" EXCLUDE
  PATTERN "tests" EXCLUDE
  PATTERN "__pycache__" EXCLUDE
  PATTERN "*.pyc" EXCLUDE
  PATTERN "*.egg-info" EXCLUDE)
install(DIRECTORY "${SRC_COPY}/" DESTINATION "${DEST}/src" USE_SOURCE_PERMISSIONS
  PATTERN "*.o" EXCLUDE)

# The Python modules in bbp/comps import each other by bare name (import pynga),
# so put them on sys.path with a .pth file (paths are relative to site-packages).
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/bbp.pth" "bbp/comps\nbbp/comps/PySeismoSoil\n")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/bbp.pth" DESTINATION "${SKBUILD_PLATLIB_DIR}")

# Also expose every built executable on PATH (like console scripts).
foreach(inst gp irikura sdsu ucsb unr usgs uwo)
  install(DIRECTORY "${SRC_COPY}/${inst}/bin/" DESTINATION "${SKBUILD_SCRIPTS_DIR}"
    USE_SOURCE_PERMISSIONS)
endforeach()
