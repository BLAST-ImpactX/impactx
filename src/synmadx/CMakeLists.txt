# synmadx: standalone MadX lattice parser imported from Synergia
# Depends on header-only Boost libraries (Spirit, Phoenix, Fusion, ...),
# found via find_package(Boost) in the top-level CMakeLists.txt

# The Python extension embeds synmadx so wheels do not depend on a separate,
# non-relocatable runtime library.
add_library(synmadx STATIC
    synergia/lattice/mx_expr.cc
    synergia/lattice/mx_parse.cc
    synergia/lattice/mx_tree.cc
    synergia/lattice/madx.cc
    synergia/lattice/lattice_tree.cc
    synergia/lattice/madx_reader.cc
    synergia/lattice/lattice.cc
    synergia/lattice/lattice_element.cc
    synergia/lattice/lattice_element_slice.cc
    synergia/lattice/lattice_element_processor.cc
    synergia/lattice/dynamic_lattice.cc
    synergia/foundation/four_momentum.cc
    synergia/foundation/reference_particle.cc
    synergia/utils/lsexpr.cc
)

set_target_properties(synmadx PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_include_directories(synmadx PUBLIC
    ${CMAKE_CURRENT_SOURCE_DIR}
)

# Boost types (e.g., boost::variant in mx_expr.h) appear in public headers
target_link_libraries(synmadx PUBLIC Boost::headers)

target_compile_features(synmadx PUBLIC cxx_std_20)

# install library
install(TARGETS synmadx
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
)

# Python bindings
if(ImpactX_PYTHON)
    nanobind_add_module(pysynmadx
        ${_ImpactX_NB_ARGS} NB_SUPPRESS_WARNINGS NOMINSIZE
        ${ImpactX_SOURCE_DIR}/src/python/synmadx.cpp
    )
    target_link_libraries(pysynmadx PRIVATE synmadx)
    set_target_properties(pysynmadx PROPERTIES
        OUTPUT_NAME synmadx_pybind
        CXX_VISIBILITY_PRESET "hidden"
        LIBRARY_OUTPUT_DIRECTORY ${CMAKE_PYTHON_OUTPUT_DIRECTORY}/impactx/synmadx
    )
    impactx_remove_other_abi_module(pysynmadx synmadx_pybind)
    if(ImpactX_PYTHON_IPO)
        impactx_enable_IPO_default(pysynmadx)
    endif()
endif()

if(BUILD_TESTING)
    add_subdirectory(tests)
endif()
