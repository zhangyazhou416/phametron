# examples/ -- runnable examples for both the C and Fortran APIs.
set(PGPLOT_EXAMPLE_INCLUDES "${PROJECT_SOURCE_DIR}/include/pgplot")

# --- C examples (cpg* API) ---
foreach(ex line_plot contour image histogram formulas multilang fonts showcase window input)
  add_executable(example_${ex} c/${ex}.c)
  target_include_directories(example_${ex} PRIVATE ${PGPLOT_EXAMPLE_INCLUDES})
  target_link_libraries(example_${ex} PRIVATE ${PGPLOT_LINK_TARGET}
    $<$<NOT:$<PLATFORM_ID:Windows>>:m>)
  if(WIN32)
    # Keep a copy of the DLL beside each example so they run in place
    # from the build tree (Unix resolves the build-tree rpath instead).
    add_custom_command(TARGET example_${ex} POST_BUILD
      COMMAND ${CMAKE_COMMAND} -E copy_if_different
              $<TARGET_FILE:pgplot> $<TARGET_FILE_DIR:example_${ex}>)
  endif()
endforeach()

# --- Fortran examples (pg* Fortran ABI, built when gfortran exists) ---
include(CheckLanguage)
check_language(Fortran)
if(CMAKE_Fortran_COMPILER)
  enable_language(Fortran)
  foreach(ex line_plot scatter)
    add_executable(example_f_${ex} f/${ex}.f)
    target_link_libraries(example_f_${ex} PRIVATE ${PGPLOT_LINK_TARGET})
  endforeach()
  message(STATUS "Examples: Fortran examples enabled")
else()
  message(STATUS "Examples: no Fortran compiler, Fortran examples skipped")
endif()

# --- LaTeX demo (optional target; needs pdflatex) ---
add_subdirectory(latex)

# Keep the example sources warning-clean like the library.
if(NOT MSVC)
  add_compile_options(-Wall -W)
endif()
