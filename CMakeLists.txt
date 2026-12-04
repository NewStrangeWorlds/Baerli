cmake_minimum_required(VERSION 3.14 FATAL_ERROR)

project(baerli C CXX)

# Options
option(BUILD_PYTHON_BINDINGS "Build the Python module (the only user interface)" ON)

# C++ standard
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Build type defaults to Release if not specified
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# Compiler flags
# -march=native is required so that Baerli and its dependencies (DisORT++, FastChem)
# agree on SIMD alignment for Eigen types
add_compile_options(-Wall -pedantic -march=native)

# When building Python bindings, all libraries (including fetched dependencies)
# must be compiled with position-independent code
if(BUILD_PYTHON_BINDINGS)
  set(CMAKE_POSITION_INDEPENDENT_CODE ON)
endif()


# Dependencies
include(FetchContent)

FetchContent_Declare(
  disortpp
  GIT_REPOSITORY https://github.com/NewStrangeWorlds/DisORT
  # main branch now includes the analytic flux/mean-intensity temperature
  # Jacobians (previously on the dev branch).
  GIT_TAG        main
  GIT_SHALLOW    TRUE
)
FetchContent_MakeAvailable(disortpp)

# Optional adding-doubling radiative transfer solver. Fetched after disortpp so
# that the shared Eigen 3.4 dependency is already populated (both repos declare an
# identical "eigen" FetchContent target). Manual populate + EXCLUDE_FROM_ALL keeps
# the upstream example/test executables out of Baerli's default build; only the
# adding_doubling library target is compiled, on demand, as a dependency.
FetchContent_Declare(
  adding_doubling
  GIT_REPOSITORY https://github.com/NewStrangeWorlds/AddingDoublingRT
  GIT_TAG        a39726198608e1d8986537fc3fde7e9057bf5ee1 # dev: Jacobian + small-stream initial-solution fixes
)
FetchContent_GetProperties(adding_doubling)
if(NOT adding_doubling_POPULATED)
  FetchContent_Populate(adding_doubling)
  add_subdirectory(
    ${adding_doubling_SOURCE_DIR}
    ${adding_doubling_BINARY_DIR}
    EXCLUDE_FROM_ALL)
endif()

set(FASTCHEM_ONLY_LIBRARY ON)
FetchContent_Declare(
  fastchem
  GIT_REPOSITORY https://github.com/newstrangeworlds/fastchem
  GIT_TAG        cf931e730aaa88315e913562b4f468cc0fd39712
)
FetchContent_MakeAvailable(fastchem)

# neoVULCAN (chemical kinetics, Python/JAX) for the kinetics coupling (baerli.KineticsCoupling).
# Not a CMake project: only fetched and its location compiled into the Python module. Override
# with -DFETCHCONTENT_SOURCE_DIR_NEOVULCAN=/path/to/neoVULCAN to use a local checkout (as for the
# other dependencies), or -DBAERLI_FETCH_NEOVULCAN=OFF to skip it.
option(BAERLI_FETCH_NEOVULCAN "Fetch neoVULCAN for the kinetics coupling" ON)
if(BAERLI_FETCH_NEOVULCAN)
  FetchContent_Declare(
    neovulcan
    GIT_REPOSITORY https://github.com/NewStrangeWorlds/neoVULCAN
    GIT_TAG        3bc981b9c725171b6428ec361bba0972ef994760 # master: banded block-matrix solver + coupling API (set_composition, warm restart)
  )
  FetchContent_MakeAvailable(neovulcan)   # no CMakeLists.txt in neoVULCAN: fetch only
  set(BAERLI_NEOVULCAN_DIR "${neovulcan_SOURCE_DIR}")
else()
  set(BAERLI_NEOVULCAN_DIR "")
endif()

# LX-MIE (Kitzmann & Heng 2018): Mie efficiencies for the cloud optics. Only the library target in
# src/mie is built. Override with -DFETCHCONTENT_SOURCE_DIR_LXMIE=/path/to/lx-mie for a local checkout.
FetchContent_Declare(
  lxmie
  GIT_REPOSITORY https://github.com/newstrangeworlds/lx-mie
  GIT_TAG        38cc6d97c2268d58c41ccfc3955283ab6ee2ca44 # master: C++ and Python entry points accept n+ik or n-ik
)
FetchContent_GetProperties(lxmie)
if(NOT lxmie_POPULATED)
  FetchContent_Populate(lxmie)
  add_subdirectory(${lxmie_SOURCE_DIR}/src/mie ${lxmie_BINARY_DIR} EXCLUDE_FROM_ALL)
endif()

find_package(OpenMP REQUIRED C CXX)

if(BUILD_PYTHON_BINDINGS)
  FetchContent_Declare(
    pybind11
    GIT_REPOSITORY https://github.com/pybind/pybind11.git
    GIT_TAG        v2.13.6
    GIT_SHALLOW    TRUE
  )
  FetchContent_MakeAvailable(pybind11)
endif()


# Library sources
set(LIB_SRC
  src/additional/aux_functions.cpp
  src/additional/thermodynamic_data.cpp
  src/spectral_grid/convert.cpp
  src/spectral_grid/spectral_grid.cpp
  src/spectral_grid/spectral_grid_interpolate.cpp
  src/transport_coeff/cross_section_file.cpp
  src/transport_coeff/opacity_species.cpp
  src/transport_coeff/sampled_data.cpp
  src/transport_coeff/species_rayleigh_cross_sections.cpp
  src/transport_coeff/transport_coeff.cpp
  src/transport_coeff/co2_cia.cpp
  src/transport_coeff/h2o_cia.cpp
  src/transport_coeff/h_m.cpp
  src/radiative_transfer/discrete_ordinate.cpp
  src/radiative_transfer/adding_doubling.cpp
  src/radiative_transfer/toon_source_function.cpp
  src/atmosphere/atmosphere.cpp
  src/atmosphere/eddy_diffusion.cpp
  src/chemistry/isoprofile_chemistry.cpp
  src/chemistry/fastchem_chemistry.cpp
  src/chemistry/fixed_chemistry.cpp
  src/chemistry/mw_humidity_chemistry.cpp
  src/chemistry/quench_chemistry.cpp
  src/chemistry/external_chemistry.cpp
  src/cloud/fixed_cloud.cpp
  src/cloud/cloud_optics.cpp
  src/cloud/mie_slab_cloud.cpp
  src/cloud/fall_velocity.cpp
  src/cloud/ackerman_marley_cloud.cpp
  src/temperature/guillot_temperature.cpp
  src/temperature/milne_solution_temperature.cpp
  src/temperature/time_stepping_temperature.cpp
  src/temperature/time_stepping_lre_temperature.cpp
  src/temperature/helios_temperature.cpp
  src/temperature/linearised_temperature_correction.cpp
  src/temperature/clima_rce_correction.cpp
  src/convection/dry_adiabatic.cpp
  src/convection/mixing_length.cpp
  src/convection/moist_adiabatic.cpp
)

# Static library
add_library(baerli_lib STATIC ${LIB_SRC})
target_link_libraries(baerli_lib PUBLIC fastchem_lib OpenMP::OpenMP_CXX disortpp adding_doubling lxmie_lib)
# built-in data (refractive indices for the cloud optics, ...)
target_compile_definitions(baerli_lib PRIVATE BAERLI_DATA_DIR="${CMAKE_SOURCE_DIR}/data")
# Eigen (shared FetchContent populated by disortpp) -- for unsupported/Eigen/NonLinearOptimization
# (MINPACK hybrj port) used by the clima RCE corrector's inner solver.
target_include_directories(baerli_lib PRIVATE ${eigen_SOURCE_DIR})
set_target_properties(baerli_lib PROPERTIES POSITION_INDEPENDENT_CODE ON)

# Python module: the compiled core `_baerli` is placed inside the pure-Python package
# `baerli/` in the source tree, so `import baerli` works from the repository root.
if(BUILD_PYTHON_BINDINGS)
  pybind11_add_module(_baerli src/python/bindings.cpp)
  target_link_libraries(_baerli PRIVATE baerli_lib)
  target_compile_definitions(_baerli PRIVATE BAERLI_NEOVULCAN_DIR="${BAERLI_NEOVULCAN_DIR}")
  set_target_properties(_baerli PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY ${CMAKE_SOURCE_DIR}/baerli)
  install(TARGETS _baerli LIBRARY DESTINATION baerli)
endif()
