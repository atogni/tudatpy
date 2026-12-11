# CMakeLists.txt for DIVA (MATH77, variable-order Adams integrator, C version)
# The C files are from netlib mathc90 and do not change. fcrt.h and fhelp.c
# are new work for this fork. See README.md in this folder.

add_library(tudat_diva STATIC
    diva.c
    dmess.c
    mess.c
    optchk.c
    fhelp.c
)

# The C files are not in a unity build: their static names and the macros of
# fcrt.h conflict.
set_target_properties(tudat_diva PROPERTIES
    C_STANDARD 11
    C_STANDARD_REQUIRED ON
    C_EXTENSIONS OFF
    UNITY_BUILD OFF
    POSITION_INDEPENDENT_CODE ON
    ARCHIVE_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/lib"
)

# dmess.c and mess.c both define the common blocks messcc, cmessi and cmessc
# as C tentative definitions. GCC 10 and later and Clang 11 and later use
# -fno-common by default; then the link fails with "multiple definition".
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    target_compile_options(tudat_diva PRIVATE -fcommon)
endif()

target_include_directories(tudat_diva PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")

if(UNIX)
    target_link_libraries(tudat_diva PRIVATE m)
endif()

add_library(Tudat::tudat_diva ALIAS tudat_diva)

# The installed tudat_numerical_integrators links to tudat_diva.
install(TARGETS tudat_diva
    EXPORT tudat_export
    ARCHIVE DESTINATION "${INSTALL_LIB_DIR}"
)
