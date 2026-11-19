cmake_minimum_required(VERSION 3.15)
project(osd_cc LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(pybind11 CONFIG REQUIRED)
find_package(Threads REQUIRED)

# Point OPENSUBDIV_ROOT to your OpenSubdiv install prefix.
# OpenSubdiv must be built with -DCMAKE_POSITION_INDEPENDENT_CODE=ON
# (libosdCPU.a already contains Far, Vtr and Sdc).
# export OPENSUBDIV_ROOT="/home/basti/Software/OpenSubdiv"
find_path(OSD_INCLUDE opensubdiv/version.h HINTS ${OPENSUBDIV_ROOT}/include)
find_library(OSD_CPU_LIB osdCPU HINTS ${OPENSUBDIV_ROOT}/lib)
if(NOT OSD_INCLUDE OR NOT OSD_CPU_LIB)
  message(FATAL_ERROR "OpenSubdiv not found: set -DOPENSUBDIV_ROOT=<prefix>")
endif()

pybind11_add_module(_osd_cc osd_cc.cpp)
target_include_directories(_osd_cc PRIVATE ${OSD_INCLUDE})
target_link_libraries(_osd_cc PRIVATE ${OSD_CPU_LIB} Threads::Threads)

# Build:
#   cmake -S . -B build -DOPENSUBDIV_ROOT=/homa/basti/Software/OpenSubdiv -DPython_EXECUTABLE=$(which python) -Dpybind11_DIR=$(python -m pybind11 --cmakedir)
#   cmake --build build -j
#   cp build/_osd_cc*.so .
