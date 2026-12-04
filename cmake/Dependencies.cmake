# Dependencies for the unified KAMEL project
# Fetch or find external libraries once, for all subprojects

# Set up module path for fetch modules
list(APPEND CMAKE_MODULE_PATH "${CMAKE_SOURCE_DIR}/cmake")
include(${CMAKE_SOURCE_DIR}/cmake/ItpDeps.cmake)
include(${CMAKE_SOURCE_DIR}/cmake/DependencyPins.cmake)

# Core dependencies
include(FetchLapack)
include(FetchSUNDIALS)

# fortnum is the single numerical core for KAMEL (special functions,
# quadrature, ODE, root finding). The Fortran target `fortnum` backs the
# KIM/KiLCA Fortran sources; ${fortnum_SOURCE_DIR}/include holds fortnum.h for
# the C/C++ sources. Added before libneo, which asks for fortnum as well.
itp_add_dependency(
    fortnum
    REF ${KAMEL_FORTNUM_REF}
    GIT_REPOSITORY https://github.com/lazy-fortran/fortnum.git
    TARGET fortnum
)
FetchContent_GetProperties(fortnum)

# After fortnum: FortSparse fetches its own fortnum pin when no fortnum target exists.
include(FetchFortSparse)

if(APPLE)
    execute_process(
        COMMAND xcrun --show-sdk-path
        OUTPUT_VARIABLE _kamel_sdk
        OUTPUT_STRIP_TRAILING_WHITESPACE
    )
    set(ZLIB_INCLUDE_DIR "${_kamel_sdk}/usr/include" CACHE PATH "" FORCE)
endif()
itp_add_dependency(
    fortio
    REF ${KAMEL_FORTIO_REF}
    GIT_REPOSITORY https://github.com/lazy-fortran/fortio.git
    TARGET fortio
)
if(APPLE AND TARGET ZLIB::ZLIB)
    get_target_property(_zlib_real ZLIB::ZLIB ALIASED_TARGET)
    if(NOT _zlib_real)
        set(_zlib_real ZLIB::ZLIB)
    endif()
    if(_zlib_real)
        get_target_property(_zlib_includes ${_zlib_real} INTERFACE_INCLUDE_DIRECTORIES)
        if(_zlib_includes)
            list(FILTER _zlib_includes EXCLUDE REGEX "/MacOSX\\.sdk/usr/include/?$")
            set_property(
                TARGET ${_zlib_real}
                PROPERTY INTERFACE_INCLUDE_DIRECTORIES "${_zlib_includes}"
            )
        endif()
    endif()
endif()

# QL-Balance sparse module (shared dependency)
set(QLBALANCE_BASE "${CMAKE_SOURCE_DIR}/QL-Balance/src/base")
file(GLOB SPARSE_SOURCES "${QLBALANCE_BASE}/sparse_mod.f90")
add_library(sparse STATIC ${SPARSE_SOURCES})
set_target_properties(
    sparse
    PROPERTIES
        LINKER_LANGUAGE Fortran
        ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/install/lib/"
        Fortran_MODULE_DIRECTORY "${CMAKE_BINARY_DIR}/OBJS/sparse/"
)

# Native FortSparse is the shared sparse numerical implementation.
target_link_libraries(sparse PUBLIC fortsparse)
# Make module directory available
target_include_directories(sparse PUBLIC "${QLBALANCE_BASE}")

# libneo is added before NEO-RT, so KAMEL's pin is the one built and a
# different request from NEO-RT is reported.
itp_add_dependency(libneo REF ${KAMEL_LIBNEO_REF} TARGET LIBNEO::magfie)

# NEO-RT (NTV torque in QL-Balance).
itp_add_dependency(
    neo_rt
    REF ${KAMEL_NEO_RT_REF}
    GIT_REPOSITORY https://github.com/itpplasma/NEO-RT.git
    TARGET neo_rt
)
