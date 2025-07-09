#################

# Set an environment variable CANTERA_INCLUDE_PATH, e.g., /usr/local/cantera/include
# Set an environment variable CMAKE_PREFIX_PATH with paths for find_library etc to search
# or add: HINTS "/path/to/lib/dir" at the end of the find_library call
# NOTE: below, target include directories and link directories has usr/local before CONDA_PREFIX.
#       You should have the same order in your CMAKE_PREFIX_PATH

#--------------------

add_executable(lem.x)
target_sources(lem.x PRIVATE main.cc
                             lem.cc
                             data_scalar.cc)
if(REACTIONS)
    target_sources(lem.x PRIVATE data_combustion.cc
                                 streams.cc)
endif()

#--------------------

set_property(TARGET lem.x PROPERTY INSTALL_RPATH_USE_LINK_PATH TRUE)  # adds LC_RPATH to executable

find_library(YAML yaml-cpp)
target_include_directories(lem.x PRIVATE "$ENV{CONDA_PREFIX}/include")
target_link_libraries(lem.x ${YAML})

if(REACTIONS)
    add_compile_definitions(REACTIONS)

    find_library(CANTERA NAMES cantera_shared cantera)
    #find_library(SUNCV   sundials_cvodes)
    #find_library(SUNNV   sundials_nvecserial)
    target_link_directories(lem.x PRIVATE "$ENV{CONDA_PREFIX}/lib")
    target_link_libraries(lem.x ${CANTERA} ${SUNCV} ${SUNNV})
endif()

#--------------------

install(TARGETS lem.x DESTINATION "${PROJECT_SOURCE_DIR}/run")
