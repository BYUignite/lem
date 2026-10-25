# Set an environment variable CANTERA_INCLUDE_PATH, e.g., /usr/local/cantera/include
# Set an environment variable CMAKE_PREFIX_PATH with paths for find_library etc to search
# or add: HINTS "/path/to/lib/dir" at the end of the find_library call
# NOTE: below, target include directories and link directories has usr/local before CONDA_PREFIX.
#       You should have the same order in your CMAKE_PREFIX_PATH

add_executable(lem.x)
target_sources(lem.x PRIVATE main.cc
                             LEM.cc
                             Thermo.cc
                             Variable_scal.cc
                             Variable_ygas.cc
                             Variable_enth.cc
                             batchReactor.cc
                             regrid.cc)

set_property(TARGET lem.x PROPERTY INSTALL_RPATH_USE_LINK_PATH TRUE)  # adds LC_RPATH to executable

find_library(YAML yaml-cpp   REQUIRED)
find_library(CANTERA cantera REQUIRED)

target_include_directories(lem.x PRIVATE "$ENV{CONDA_PREFIX}/include")
target_link_libraries(lem.x ${CANTERA} ${YAML})

install(TARGETS lem.x DESTINATION "${PROJECT_SOURCE_DIR}/run")
