# VendoredPGPLOT.cmake — builds the C11 PGPLOT rewrite vendored in our
# sister project (../phasar/third_party/pgplot) as an OBJECT library, so
# Phametron's plot module can link it without installing anything.
#
# Layout mirrors Phasar's cmake/VendoredPGPLOT.cmake: a pgpack step packs
# the Hershey font table into C sources, pgplot_config.h records which
# optional drivers were found, and the compiled objects stay private to
# the Phametron build.
#
# Source location (no copy — a single shared checkout across projects):
#   cmake -DPHAMETRON_PGPLOT_DIR=/path/to/phasar/third_party/pgplot ..
# Default: ${CMAKE_SOURCE_DIR}/../phasar/third_party/pgplot

set(_PG_SRC_ROOT "${PHAMETRON_PGPLOT_DIR}")
if(NOT _PG_SRC_ROOT)
    set(_PG_SRC_ROOT "${CMAKE_SOURCE_DIR}/../phasar/third_party/pgplot")
endif()
set(_PG_SRC_ROOT "${_PG_SRC_ROOT}" CACHE PATH "PGPLOT (C11 rewrite) source root")
set(_PG_BIN_ROOT "${CMAKE_BINARY_DIR}/_deps/pgplot")

if(NOT EXISTS "${_PG_SRC_ROOT}/CMakeLists.txt")
    message(WARNING
        "PGPLOT source root not found at '${_PG_SRC_ROOT}' — the plot module "
        "will be skipped. Point PHAMETRON_PGPLOT_DIR at phasar's "
        "third_party/pgplot checkout to enable plotting.")
    set(PHAMETRON_HAVE_PGPLOT OFF)
    return()
endif()

file(READ "${_PG_SRC_ROOT}/VERSION" _PG_VER_RAW)
string(STRIP "${_PG_VER_RAW}" _PG_VERSION)
message(STATUS "PGPLOT ${_PG_VERSION} from ${_PG_SRC_ROOT}")

set(PHAMETRON_PGPLOT_LINK_LIBS)
set(_PG_EXTRA_INCLUDES)

# Optional drivers: each probe gracefully degrades. The PostScript driver
# needs nothing beyond libc, so plotting always has at least one device.
find_package(PNG QUIET)
set(_PG_WITH_PNG 0)
if(PNG_FOUND)
    set(_PG_WITH_PNG 1)
    list(APPEND _PG_EXTRA_INCLUDES ${PNG_INCLUDE_DIRS})
    list(APPEND PHAMETRON_PGPLOT_LINK_LIBS ${PNG_LIBRARIES})
endif()

find_package(X11 QUIET)
set(_PG_WITH_X11 0)
if(X11_FOUND)
    set(_PG_WITH_X11 1)
    list(APPEND _PG_EXTRA_INCLUDES ${X11_INCLUDE_DIR})
    list(APPEND PHAMETRON_PGPLOT_LINK_LIBS ${X11_LIBRARIES})
endif()

set(_PG_WITH_SDL 0)
find_package(SDL2 QUIET)
if(SDL2_FOUND)
    set(_PG_WITH_SDL 1)
    list(APPEND _PG_EXTRA_INCLUDES ${SDL2_INCLUDE_DIRS})
    list(APPEND PHAMETRON_PGPLOT_LINK_LIBS ${SDL2_LIBRARIES})
elseif(PkgConfig_FOUND)
    pkg_check_modules(_PG_SDL2 QUIET sdl2)
    if(_PG_SDL2_FOUND)
        set(_PG_WITH_SDL 1)
        list(APPEND _PG_EXTRA_INCLUDES ${_PG_SDL2_INCLUDE_DIRS})
        list(APPEND PHAMETRON_PGPLOT_LINK_LIBS ${_PG_SDL2_LIBRARIES})
    endif()
endif()

list(APPEND PHAMETRON_PGPLOT_LINK_LIBS m)

# pgplot_config.h: driver availability switches consumed by pgopen().
function(_phametron_configure_pgplot_header)
    set(PGPLOT_DATA_DIR "${_PG_BIN_ROOT}/data/")
    set(PGPLOT_WITH_X11 ${_PG_WITH_X11})
    set(PGPLOT_WITH_SDL ${_PG_WITH_SDL})
    set(PGPLOT_WITH_PNG ${_PG_WITH_PNG})
    set(PGPLOT_WITH_WG  0)
    configure_file(
        "${_PG_SRC_ROOT}/cmake/pgplot_config.h.in"
        "${_PG_BIN_ROOT}/include/pgplot/pgplot_config.h"
        @ONLY
    )
endfunction()
# Scoped so PROJECT_VERSION is not clobbered (CMake >= 3.18 quirk).
function(_phametron_configure_pgplot_header_scoped)
    set(_pg_version_backup "${PROJECT_VERSION}")
    file(READ "${_PG_SRC_ROOT}/VERSION" PROJECT_VERSION)
    string(STRIP "${PROJECT_VERSION}" PROJECT_VERSION)
    _phametron_configure_pgplot_header()
    set(PROJECT_VERSION "${_pg_version_backup}" PARENT_SCOPE)
endfunction()
_phametron_configure_pgplot_header_scoped()

# pgpack packs the Hershey font table into embeddable C sources.
add_executable(phametron_pgpack "${_PG_SRC_ROOT}/src/font/pgpack.c")
set_target_properties(phametron_pgpack PROPERTIES C_STANDARD 11 C_STANDARD_REQUIRED ON)

set(_PG_FONT_TXT  "${_PG_SRC_ROOT}/src/font/grfont.txt")
set(_PG_FONT_DAT  "${_PG_BIN_ROOT}/font/grfont.dat")
set(_PG_FONT_GENC "${_PG_BIN_ROOT}/font/grfont_data.c")

add_custom_command(
    OUTPUT "${_PG_FONT_DAT}" "${_PG_FONT_GENC}"
    COMMAND "${CMAKE_COMMAND}" -E make_directory "${_PG_BIN_ROOT}/font"
    COMMAND $<TARGET_FILE:phametron_pgpack> "${_PG_FONT_TXT}" "${_PG_FONT_DAT}" "${_PG_FONT_GENC}"
    DEPENDS phametron_pgpack "${_PG_FONT_TXT}"
    COMMENT "Packing vendored PGPLOT Hershey font table"
    VERBATIM
)
set_source_files_properties("${_PG_FONT_GENC}" PROPERTIES GENERATED TRUE)

# Core sources (same list as Phasar's integration; drivers beyond ps/png
# are probed, so a missing X11/SDL only removes those devices).
set(_PG_SOURCES
    "${_PG_FONT_GENC}"
    pgstr.c pgsys.c pgstate.c
    font/pgfont.c
    grpckg/grinit.c grpckg/grexec.c grpckg/grpars.c grpckg/grdtyp.c
    grpckg/gropen.c grpckg/grslct.c grpckg/grclos.c grpckg/grterm.c
    grpckg/grbpic.c grpckg/grcurs.c grpckg/grepic.c grpckg/grpage.c
    grpckg/gretxt.c grpckg/grprom.c grpckg/grqcap.c grpckg/grarea.c
    grpckg/grsetc.c grpckg/grchsz.c grpckg/grsize.c grpckg/grtrn0.c
    grpckg/grtran.c grpckg/grqtyp.c grpckg/grqcol.c grpckg/grsci.c
    grpckg/grqci.c grpckg/grslw.c grpckg/grqlw.c grpckg/grsls.c
    grpckg/grqls.c grpckg/grsfnt.c grpckg/grqfnt.c grpckg/grscr.c
    grpckg/grsets.c grpckg/grfao.c grpckg/grskpb.c grpckg/grqdev.c
    grpckg/grscrl.c grpckg/grxrgb.c grpckg/grqcr.c grpckg/grimg.c
    sys/gruser.c sys/grdate.c sys/grgcom.c sys/grtter.c
    pg/pginit.c pg/pgnoto.c pg/pgopen.c pg/pgbeg.c pg/pgend.c
    pg/pgclos.c pg/pgslct.c pg/pgask.c pg/pgbbuf.c pg/pgebuf.c
    pg/pgupdt.c pg/pgpage.c pg/pgpanl.c pg/pgpap.c pg/pgsubp.c
    pg/pgsvp.c pg/pgvsiz.c pg/pgvstd.c pg/pgswin.c pg/pgvw.c
    pg/pgsch.c pg/pgset1.c pg/pgscrn.c pg/pgqset1.c pg/pgqvp.c
    pg/pgqinf.c pg/pgqdt.c
    grpckg/grmova.c grpckg/grlina.c grpckg/grmovr.c grpckg/grlinr.c
    grpckg/grlin0.c grpckg/grlin1.c grpckg/grlin2.c grpckg/grlin3.c
    grpckg/grclip.c grpckg/grclpl.c grpckg/grtxy0.c grpckg/grvct0.c
    grpckg/grvect.c grpckg/grfa.c grpckg/grpocl.c grpckg/grdot0.c
    grpckg/grdot1.c grpckg/grrec0.c grpckg/grrect.c grpckg/grmker.c
    grpckg/grsyxd.c grpckg/grsymk.c grpckg/grsymk_data.c grpckg/grsyds.c
    grpckg/grtext.c grpckg/grlen.c grpckg/grqtxt.c
    pg/pgdraw1.c pg/pgpoly.c pg/pghtch.c pg/pgrect.c pg/pgeras.c
    pg/pgtext1.c pg/pgnumb.c pg/pgqcs.c pg/pglen.c pg/pgtbox.c
    pg/pgcont.c pg/pgaxis.c pg/pgcons.c pg/pgcl.c pg/pgimage.c
    pg/pgqtxt.c pg/pgmisc3.c pg/pgmsg.c pg/pgenv.c pg/pgbox.c
    pg/pgbox1.c pg/pgerr.c pg/pghist.c pg/pghi2d.c pg/pgmisc2.c
    cpg/cpgplot.c
    drivers/null/nuldriv.c
    drivers/ps/psdriv.c
    drivers/png/pndriv.c
    drivers/sdl/sdldriv.c
    drivers/pdf/pdfdriv.c
    drivers/xw/xwdriv.c
    drivers/ppm/ppdriv.c
    drivers/gif/gidriv.c
    drivers/latex/lxdriv.c
    drivers/cgm/cgdriv.c
    drivers/win/wgdriv.c
    drivers/registry.c
)

set(_PG_EXPANDED)
foreach(_rel ${_PG_SOURCES})
    if(IS_ABSOLUTE "${_rel}")
        list(APPEND _PG_EXPANDED "${_rel}")
    else()
        list(APPEND _PG_EXPANDED "${_PG_SRC_ROOT}/src/${_rel}")
    endif()
endforeach()

add_library(phametron_pgplot_objs OBJECT ${_PG_EXPANDED})
set_target_properties(phametron_pgplot_objs PROPERTIES
    C_STANDARD 11
    C_STANDARD_REQUIRED ON
    POSITION_INDEPENDENT_CODE ON
)
target_include_directories(phametron_pgplot_objs SYSTEM
    PRIVATE
        "${_PG_SRC_ROOT}/src"
        "${_PG_SRC_ROOT}/include/pgplot"
        ${_PG_EXTRA_INCLUDES}
    PUBLIC
        $<BUILD_INTERFACE:${_PG_SRC_ROOT}/include>
        $<BUILD_INTERFACE:${_PG_BIN_ROOT}/include>
)
target_compile_definitions(phametron_pgplot_objs PRIVATE PGPLOT_DATA_DIR="${_PG_BIN_ROOT}/data/")
target_compile_options(phametron_pgplot_objs PRIVATE -w)

# Colour table shipped alongside the library.
file(MAKE_DIRECTORY "${_PG_BIN_ROOT}/data")
file(COPY "${_PG_SRC_ROOT}/data/rgb.txt" DESTINATION "${_PG_BIN_ROOT}/data")

set(PHAMETRON_HAVE_PGPLOT ON)

set(PHAMETRON_PGPLOT_INCLUDE_DIRS
    "${_PG_SRC_ROOT}/include"
    "${CMAKE_BINARY_DIR}/_deps/pgplot/include"
)
