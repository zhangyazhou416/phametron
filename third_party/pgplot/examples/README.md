# Examples

Runnable examples for both APIs. Each program takes the device name as
its first argument; the default is `/ps` (writes `pgplot.ps` in the
current directory). Other useful devices: `/png`, `/pdf`, `/sdl`, `/xw`, `/null`.

Build with the rest of the project (`PGPLOT_BUILD_EXAMPLES=ON`, the
default), or disable with `-DPGPLOT_BUILD_EXAMPLES=OFF`.

## C examples (`c/`, uses `cpg*` from `cpgplot.h`)

| Program | Demonstrates |
|---|---|
| `example_line_plot` | `cpgopen`/`cpgenv`/`cpglab`/`cpgline` — a labelled sine curve |
| `example_contour` | `cpgcont` — contour lines of two 2-D Gaussians |
| `example_image` | `cpgimag` + `cpgctab` + `cpgwedg` — image with rainbow colour table and colour bar |
| `example_histogram` | `cpghist` + `cpgerrb` — histogram with Poisson error bars |
| `example_showcase` | high-detail composite: Mandelbrot escape-time map (`cpgimag`, 225-step rainbow) + 30 `cpgcont` levels + escape-orbit polyline + `cpgwedg` |
| `example_formulas` | TeX-style markup in labels: greek letters, super/subscripts, inline fonts — a damped oscillation with its formula in the title |
| `example_multilang` | UTF-8 text: labels in English, Spanish, German, French, Russian, Greek, Chinese, Japanese and Korean on one plot (fontconfig-discovered fallback faces) |
| `example_fonts` | `cpgscf` — the four built-in font styles and inline font escapes |
| `example_window` | `cpgcurs` — interactive marker placement on `/sdl` |
| `example_input` | `cpgband` + `cpgcurs` — all eight rubber-band modes, mouse-button aliases (`A`/`D`/`X`), and keyboard commands (`0`-`7`, `p`, `c`, `h`, `q`) |

## Fortran examples (`f/`, uses the Fortran ABI `pg*`)

| Program | Demonstrates |
|---|---|
| `example_f_line_plot` | the sine curve again, in Fortran, linked against the C library unchanged |
| `example_f_scatter` | `pgpt` (Hershey markers), `pgptxt`, `pgtbox` — scatter plot with annotation |

## Running

```bash
cd build/examples        # after cmake --build build
./example_line_plot /ps      # -> pgplot.ps
./example_line_plot /png     # -> pgplot.png
./example_line_plot /pdf     # -> pgplot.pdf
./example_line_plot /null    # runs without output (smoke test)
./example_window /sdl        # interactive: click to place markers, X quits
./example_input /sdl         # interactive: rubber-band modes + keys, q quits
./example_fonts /pdf         # the four built-in font styles
PGPLOT_NATIVE_TEXT=1 ./example_fonts /pdf   # Helvetica/Times outline text
```

Native (outline) text is on by default for capable drivers; see the
"Fonts and native text" section
of the top-level README.

## LaTeX output (`latex/`)

`latex/demo.tex` is a compilable document that embeds the `picture`
environment written by the `/latex` driver (details in
[latex/README.md](latex/README.md)).  Build it with

```bash
cmake --build build --target latex_demo
```

(available when `pdflatex` was found at configure time), or manually:

```bash
cd latex
../../build/examples/example_contour pgplot.tex/latex
pdflatex demo.tex
```

For Fortran compilation outside CMake:

```bash
gfortran f/line_plot.f -o line_plot -I<prefix>/include -L<prefix>/lib -lpgplot
```
