# latex/ -- typeset demo.tex with the /LATEX driver output.
# Optional: adds the `latex_demo` target (not part of the default build)
# when a LaTeX compiler is available.  It reproduces the manual sequence
#   example_contour pgplot.tex/latex && pdflatex demo.tex
# but keeps every product (pgplot.tex, demo.tex copy, demo.pdf, aux/log)
# in the build tree instead of the source directory.
find_package(LATEX QUIET COMPONENTS PDFLATEX)
if(NOT LATEX_FOUND)
  message(STATUS "Examples: no pdflatex, LaTeX demo skipped")
  return()
endif()
message(STATUS "Examples: LaTeX demo target (latex_demo) with ${PDFLATEX_COMPILER}")

set(LATEX_DEMO_DIR "${CMAKE_CURRENT_BINARY_DIR}")

# The /LATEX device writes pgplot.tex to the current directory, so the
# figure is drawn with the build subdir as cwd.  grfont.dat is located
# through PGPLOT_FONT because the compiled-in DEFDIR only exists after
# installation.
add_custom_command(
  OUTPUT "${LATEX_DEMO_DIR}/pgplot.tex"
  COMMAND "${CMAKE_COMMAND}" -E env
          "PGPLOT_FONT=${PROJECT_BINARY_DIR}/src/font/grfont.dat"
          "$<TARGET_FILE:example_contour>" pgplot.tex/latex
  DEPENDS example_contour
  WORKING_DIRECTORY "${LATEX_DEMO_DIR}"
  COMMENT "Drawing demo figure with example_contour (/LATEX driver)"
  VERBATIM)

# Copy demo.tex next to pgplot.tex so \input{pgplot.tex} resolves, then
# typeset.  A single pass suffices: the document has no \ref/\cite.
add_custom_command(
  OUTPUT "${LATEX_DEMO_DIR}/demo.pdf"
  COMMAND "${CMAKE_COMMAND}" -E copy
          "${CMAKE_CURRENT_SOURCE_DIR}/demo.tex" "${LATEX_DEMO_DIR}/demo.tex"
  COMMAND "${PDFLATEX_COMPILER}" -interaction=nonstopmode -halt-on-error demo.tex
  DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/demo.tex" "${LATEX_DEMO_DIR}/pgplot.tex"
  WORKING_DIRECTORY "${LATEX_DEMO_DIR}"
  COMMENT "Typesetting demo.tex with pdflatex"
  VERBATIM)

add_custom_target(latex_demo DEPENDS "${LATEX_DEMO_DIR}/demo.pdf")
