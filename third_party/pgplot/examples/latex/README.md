# LaTeX example

`demo.tex` is a small article-class document that embeds a drawing made
with the PGPLOT `/latex` driver.  The driver emits a self-contained
LaTeX `picture` environment (`\setlength{\unitlength}{0.25pt}` plus
`\put`/`\line`/`\multiput` primitives), which any LaTeX2e document can
`\input` directly.

## Text

Text is typeset with LaTeX fonts (native-text opcode 31), not drawn as
Hershey strokes: PGPLOT font 1 maps to Helvetica (`phv`), fonts 2–4 to
Times Roman/Italic/BoldItalic (`ptm`).  Widths come from the same AFM
metrics as the `/PDF` and `/PS` drivers, so justification and alignment
are preserved.  Rotated labels are emitted with `\rotatebox`, therefore
documents containing them need `\usepackage{graphicx}` (`demo.tex`
loads it).  Characters outside printable ASCII (Greek letters, markers)
still fall back to stroke glyphs.  Set `PGPLOT_NATIVE_TEXT=0` to get
the stroke-font output of the original driver.

## Image plots (PGIMAG / PGGRAY)

The original `/latex` driver has two colours and silently drops image
data (the `PGIMAG: not enough colors available` warning).  This rewrite
renders images as **vector cells inside the picture** instead: the
pixel rows are colour-quantised, adaptively downsampled and merged into
rectangles emitted as
`\put(x,y){\color[RGB]{r,g,b}\rule{w\unitlength}{h\unitlength}}`.

Such figures require `\usepackage{xcolor}` in the enclosing document
(`demo.tex` loads it).  The resolution is chosen automatically so the
rectangle count stays within TeX's main-memory budget (18000 cells by
default); raise or lower it with `PGPLOT_LATEX_MAXRECTS`.

Environment variables:

| Variable | Effect |
|---|---|
| `PGPLOT_LATEX_IMAGE` unset / `1` / `vector` | vector cells (default) |
| `PGPLOT_LATEX_IMAGE=0` | original two-colour behaviour (images omitted) |
| `PGPLOT_LATEX_IMAGE=raster` | embed a PNG via `\includegraphics` instead (needs libpng and `\usepackage{graphicx}`) |
| `PGPLOT_LATEX_MAXRECTS` | vector-cell budget (default 18000; smaller = coarser, larger = more TeX memory) |

## Generate the figure and compile

### With CMake (recommended)

The build system wraps the two steps in a single target.  It is
registered when configure-time `find_package(LATEX)` finds `pdflatex`
(otherwise it is skipped with a status message) and is not part of the
default build:

```bash
cmake --build build --target latex_demo
```

The target runs `example_contour` to draw the figure, copies `demo.tex`
next to it, and typesets — every product lands in the build tree:

```
build/examples/latex/pgplot.tex
build/examples/latex/demo.tex
build/examples/latex/demo.pdf
```

`example_contour` runs with `PGPLOT_FONT` pointed at the build tree's
`src/font/grfont.dat`, so the target works before installation.

### Manually

From this directory:

```bash
../../build/examples/example_contour pgplot.tex/latex
pdflatex demo.tex
```

The first command draws the contour example to the `/latex` device; the
driver writes its default file name `pgplot.tex` in the current
directory (it needs `PGPLOT_FONT` to point at a `grfont.dat`, e.g.
`../../build/src/font/grfont.dat`).  `demo.tex` then embeds it in a
`figure`:

```latex
\begin{figure}[htbp]
  \centering
  \input{pgplot.tex}
  \caption{...}
\end{figure}
```

Any example (or your own program) can produce the figure instead, e.g.

```bash
../../build/examples/example_line_plot pgplot.tex/latex
```

## Layout notes

The picture is 1728x1728 units at 0.25pt per unit, i.e. 432pt (6in)
square.  With `margin=1in` that fits the text width of both A4 and
letter paper, so the document includes it unscaled.  If you use a
narrower layout, scale it with `graphicx`:

```latex
\usepackage{graphicx}
...
\resizebox{\textwidth}{!}{\input{pgplot.tex}}
```

Compilation works with `pdflatex`, `lualatex`, `xelatex`, or `latex`
(DVI).  `pgplot.tex`, `demo.pdf`, `demo.aux`, `demo.log` and other
build products are git-ignored.
