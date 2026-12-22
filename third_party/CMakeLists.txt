# Third-party libraries.
#
# Header-only deps are INTERFACE targets with SYSTEM includes; compiled deps
# (jpleph, sofa) are static libraries built from vendored sources so their
# warnings never pollute the Phametron build.

add_library(phametron_cli11 INTERFACE)
target_include_directories(phametron_cli11 SYSTEM INTERFACE
    "${CMAKE_CURRENT_SOURCE_DIR}/cli11/include"
)
add_library(phametron::cli11 ALIAS phametron_cli11)

# ---------------------------------------------------------------------------
# jpleph — Project Pluto JPL DE binary reader, verbatim from tempo2
# (third_party/jpleph). Bit-identical interpolation matters for golden parity.
# ---------------------------------------------------------------------------
add_library(phametron_jpleph STATIC
    jpleph/jpleph.c
)
target_include_directories(phametron_jpleph SYSTEM PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/jpleph"
)
target_compile_options(phametron_jpleph PRIVATE -w)

# ---------------------------------------------------------------------------
# sofa — IAU Standards of Fundamental Astronomy (C), vendored from
# github.com/handong1979/orbitdynamics (see sofa/README.md). Used for the
# celestial-to-terrestrial chain of real observatory sites.
# ---------------------------------------------------------------------------
file(GLOB PHAMETRON_SOFA_SOURCES "${CMAKE_CURRENT_SOURCE_DIR}/sofa/*.c")
list(FILTER PHAMETRON_SOFA_SOURCES EXCLUDE REGEX "t_sofa_c\\.c$")
add_library(phametron_sofa STATIC ${PHAMETRON_SOFA_SOURCES})
target_include_directories(phametron_sofa SYSTEM PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/sofa"
)
target_compile_options(phametron_sofa PRIVATE -w)
