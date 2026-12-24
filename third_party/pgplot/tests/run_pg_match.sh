#!/bin/sh
# run_pg_match.sh -- P2 acceptance gate: run the scripted /null session
# (tests/test_pg.c) against BOTH the new C library and the ORIGINAL
# Fortran libpgplot, and diff the outputs. Environment variables:
#   PGPLOT_REF_LIB  -- path to original libpgplot.so
#   PGPLOT_REF_INC  -- (unused; declarations live in test_pg.c)
set -e
BIN_DIR="$(cd "$(dirname "$0")" && pwd)/../build/tests"
CC="${CC:-cc}"
REF_LIB="${PGPLOT_REF_LIB:-/tmp/pgplot-ref/build/.libs/libpgplot.so}"
SRC="$(cd "$(dirname "$0")" && pwd)/test_pg.c"

# The gate diffs against the ORIGINAL Fortran library; without it
# (e.g. a Windows build, or a checkout without the reference build)
# there is nothing to compare and the test skips cleanly.
if [ ! -f "$REF_LIB" ]; then
    echo "SKIP pgmatch: original Fortran libpgplot not found ($REF_LIB;"
    echo "set PGPLOT_REF_LIB to enable the acceptance gate)"
    exit 0
fi

mkdir -p "$BIN_DIR"

# 1) new library binary is built by CMake (target test_pg).

# 2) original-linked binary (same source, Fortran lib).
"$CC" -I"$(cd "$(dirname "$0")/.." && pwd)/include/pgplot" \
    "$SRC" -o "$BIN_DIR/test_pg_ref" "$REF_LIB" -lm

# 3) run both in a hermetic environment and diff. The reference run
#    needs GFORTRAN_UNBUFFERED_ALL=1 so Fortran WRITEs hit stdout
#    immediately -- otherwise the libgfortran buffer flushes at exit
#    and the two C/Fortran streams interleave non-chronologically.
#    PGPLOT_NATIVE_TEXT=0 pins the new library to the Hershey stroke
#    text so the comparison stays like-for-like against the original
#    (native outline text is on by default for capable drivers).
env -u PGPLOT_DIR -u PGPLOT_FONT -u PGPLOT_RGB -u PGPLOT_DEV -u PGPLOT_TYPE \
    PGPLOT_DEBUG=1 PGPLOT_NATIVE_TEXT=0 \
    "$BIN_DIR/test_pg_new" > "$BIN_DIR/out_new.txt"
env -u PGPLOT_DIR -u PGPLOT_FONT -u PGPLOT_RGB -u PGPLOT_DEV -u PGPLOT_TYPE \
    PGPLOT_DEBUG=1 GFORTRAN_UNBUFFERED_ALL=1 \
    LD_LIBRARY_PATH="$(dirname "$REF_LIB"):$LD_LIBRARY_PATH" \
    "$BIN_DIR/test_pg_ref" > "$BIN_DIR/out_ref.txt"

# Normalize known, accepted deviations:
#  - device count / slot identity (driver set differs while porting;
#    original numbering also depends on configure-time BUILT_DRIVERS)
#  - original font-file warnings (the rewrite embeds the font data)
normalize() {
    grep -v -e '^pgqndt=' -e '^pgqdt:' -e '^pgqdt\.' \
        -e 'Unable to read font file' \
        -e 'Use environment variable PGPLOT_FONT' \
        -e 'WARNING: file not found' \
        -e 'Looking for ' \
        "$1" > "$1.norm"
}

normalize "$BIN_DIR/out_ref.txt"
normalize "$BIN_DIR/out_new.txt"
ok=1

if diff -u "$BIN_DIR/out_ref.txt.norm" "$BIN_DIR/out_new.txt.norm"; then
    echo "pgmatch: stdout identical (modulo normalized lines)"
else
    echo "pgmatch: STDOUT DIFFERS"
    ok=0
fi

# P4 gate: PostScript golden comparison. Each binary opens /ps in its
# own directory; the volatile %%For/%%CreationDate lines are stripped.
mkdir -p "$BIN_DIR/ps_new" "$BIN_DIR/ps_ref"
(cd "$BIN_DIR/ps_new" && env -u PGPLOT_DIR -u PGPLOT_FONT -u PGPLOT_RGB \
    -u PGPLOT_DEV -u PGPLOT_TYPE PGPLOT_NATIVE_TEXT=0 \
    "$BIN_DIR/test_pg_new" /ps \
    > run.log 2>&1)
(cd "$BIN_DIR/ps_ref" && env -u PGPLOT_DIR -u PGPLOT_RGB \
    -u PGPLOT_DEV -u PGPLOT_TYPE PGPLOT_DEBUG=1 GFORTRAN_UNBUFFERED_ALL=1 \
    PGPLOT_FONT=/tmp/pgplot-ref/build/fonts/grfont.dat \
    LD_LIBRARY_PATH="$(dirname "$REF_LIB"):$LD_LIBRARY_PATH" \
    "$BIN_DIR/test_pg_ref" /ps > run.log 2>&1)
# The original writes padded fixed-length buffers (trailing blanks);
# PostScript ignores them, so strip trailing whitespace on both sides.
sed -e '/^%%For:/d' -e '/^%%CreationDate:/d' -e 's/[ ]*$//' \
    "$BIN_DIR/ps_new/pgplot.ps" > "$BIN_DIR/ps_new/norm.ps"
sed -e '/^%%For:/d' -e '/^%%CreationDate:/d' -e 's/[ ]*$//' \
    "$BIN_DIR/ps_ref/pgplot.ps" > "$BIN_DIR/ps_ref/norm.ps"
if diff -u "$BIN_DIR/ps_ref/norm.ps" "$BIN_DIR/ps_new/norm.ps"; then
    echo "pgmatch: PostScript identical (modulo normalized lines)"
else
    echo "pgmatch: POSTSCRIPT DIFFERS"
    ok=0
fi

[ "$ok" = 1 ] || exit 1
