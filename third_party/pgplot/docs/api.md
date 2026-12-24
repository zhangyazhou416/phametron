# PGPLOT API reference

This document describes the public interface of the C11 rewrite of
PGPLOT.  Function names, prototypes and semantics follow PGPLOT 5.2.2,
so programs written against the original library build and run
unchanged.  For the full historical description of every routine see
the PGPLOT manual; this reference lists the behaviour needed to use
the library today.

- **C API** — 110 `cpg*` functions declared in `include/pgplot/cpgplot.h`.
- **Fortran ABI** — the original `pg*_` / `gr*_` symbol set, usable by
  existing Fortran code without recompilation.
- **Driver interface** — the `pg_driver` table and opcodes in
  `include/pgplot/driver.h`.

## Contents

1. [Linking and conventions](#linking-and-conventions)
2. [Device and session control](#1-device-and-session-control)
3. [Viewport, window and clipping](#2-viewport-window-and-clipping)
4. [Attributes and their queries](#3-attributes-and-their-queries)
5. [Drawing primitives](#4-drawing-primitives)
6. [Text](#5-text)
7. [Axes and annotation](#6-axes-and-annotation)
8. [Error bars](#7-error-bars)
9. [Cursor and interactive input](#8-cursor-and-interactive-input)
10. [Histograms and binning](#9-histograms-and-binning)
11. [Contours](#10-contours)
12. [Images, vectors and colour tables](#11-images-vectors-and-colour-tables)
13. [General information](#12-general-information)
14. [Text escape sequences](#text-escape-sequences)
15. [Fortran ABI](#fortran-abi)
16. [Driver interface](#driver-interface)
17. [Environment variables](#environment-variables)

## Linking and conventions

```bash
cc app.c $(pkg-config --cflags --libs cpgplot)       # preferred
cc app.c -I<prefix>/include/pgplot -L<prefix>/lib -lpgplot -lm
```

`-lcpgplot` remains available as a compatibility symlink to the merged
`libpgplot`, so old build scripts work unchanged.

```c
#include <cpgplot.h>          /* or <pgplot/cpgplot.h> */
```

**Devices.** `cpgopen` accepts `file/type` (for example
`plot.pdf/pdf`), `/type` (default file name), or `?` to prompt on the
terminal.  If the argument is blank the `PGPLOT_DEV` environment
variable is used.  A positive return value is the device identifier for
`cpgslct`; zero or a negative value means the device could not be
opened.  See the device table in the top-level README for the available
types (`/PDF`, `/PS`, `/PNG`, `/SDL`, `/XWINDOW`, …).

**Coordinates.** Most drawing routines take *world coordinates*, the
coordinate system established by `cpgenv`/`cpgswin`.  Functions whose
arguments are described as viewport coordinates use normalized device
coordinates (0–1) or inches, as noted.  Angles are in degrees,
counterclockwise.

**Colours.** Colour is selected by index: index 0 is the background and
index 1 the foreground by default.  `cpgscr`, `cpgshls` and `cpgscrn`
change the representation of an index.  Image routines use the index
range set by `cpgscir`.

**Buffering.** `cpgbbuf`/`cpgebuf` bracket a batch of output;
`cpgupdt` flushes pending output without disturbing the buffering
level.

**Errors.** Drawing routines return `void`; invalid arguments and
device errors produce warnings on standard output rather than
exceptions.  Query routines return values through pointer arguments.

**Threads.** The library keeps global device state and is not
thread-safe.  Use one PGPLOT session per thread/process.

## C API

### 1. Device and session control

| Function | Description |
|---|---|
| `int cpgopen(const char *device)` | Open a device and make it current. Returns a positive device id, or ≤ 0 on failure. |
| `int cpgbeg(int unit, const char *file, int nxsub, int nysub)` | Legacy open interface; `unit = 0` opens `file` via `cpgopen`, and `nxsub`/`nysub` subdivide the surface. Returns 1 on success, 0 on failure. |
| `void cpgclos(void)` | Close the selected device. Other open devices are unaffected. |
| `void cpgend(void)` | Close all open devices and terminate plotting. |
| `void cpgslct(int id)` | Select an open device by the id returned by `cpgopen`. |
| `void cpgask(Logical flag)` | Enable/disable the “press RETURN before clearing the screen” prompt on new pages. |
| `void cpgpage(void)` | Advance to the next page/panel, clearing the view surface (after prompting if enabled). |
| `void cpgpanl(int nxc, int nyc)` | Select panel (`nxc`,`nyc`), 1-based, in the current subdivision. |
| `void cpgsubp(int nxsub, int nysub)` | Divide the view surface into `nxsub × nysub` panels. |
| `void cpgpap(float width, float aspect)` | Set the view surface size: `width` in inches and `aspect = height/width`. Starts a new page. |
| `void cpgscrl(float dx, float dy)` | Scroll the viewport contents by whole pixels so that the window shifts by (`dx`,`dy`) in world coordinates. Requires the device `SCROLL` capability (`cpgqinf`). |
| `void cpgupdt(void)` | Flush pending output to the device without changing the `cpgbbuf` count. |
| `void cpgbbuf(void)` | Begin a batch of output (buffer subsequent drawing). |
| `void cpgebuf(void)` | End a batch and flush it. |
| `void cpgsave(void)` | Push the current attributes and pen position onto a 20-entry save stack. |
| `void cpgunsa(void)` | Pop and restore the last `cpgsave` state. |
| `void cpgldev(void)` | List the available device types on standard output. |
| `void cpgiden(void)` | Write the user name and current date/time at the bottom of the plot. |
| `void cpgetxt(void)` | Erase alpha-screen text without touching graphics (no-op on devices without alpha text). |

`cpgsave`/`cpgunsa` save font, character height, colour index, fill
style, line style, line width, pen position, arrow-head style, hatch
style and clipping state — not colour representations.

### 2. Viewport, window and clipping

The *viewport* is the rectangle on the view surface through which the
graph is seen; the *window* is the range of world coordinates mapped
onto it.

| Function | Description |
|---|---|
| `void cpgsvp(float xleft, float xright, float ybot, float ytop)` | Set the viewport in normalized device coordinates (0–1). |
| `void cpgvsiz(float xleft, float xright, float ybot, float ytop)` | Set the viewport in inches from the lower-left corner of the view surface. |
| `void cpgvstd(void)` | Set the standard viewport: the full surface less a margin of four character heights. |
| `void cpgswin(float x1, float x2, float y1, float y2)` | Set the world-coordinate window. `x2 < x1` or `y2 < y1` reverses the axis. |
| `void cpgwnad(float x1, float x2, float y1, float y2)` | Set the window and adjust the viewport so that the x and y scales are equal (`x` and `y` units have the same physical size). |
| `void cpgenv(float xmin, float xmax, float ymin, float ymax, int just, int axis)` | Establish a complete plot environment: new page, window, viewport, and (depending on `axis`) box and labels. `just = 1` forces equal scales. `axis = -2` none, `-1` box only, `0` box + coordinate labels, `1` + axes, `2` + grid, `10`/`20`/`30` logarithmic x/y/both. `PGPLOT_ENVOPT` adds `cpgbox` option letters. |
| `void cpgsclp(int state)` | Enable (`state = 1`) or disable (`state = 0`) clipping at the viewport edge. |
| `void cpgqvp(int units, float *x1, float *x2, float *y1, float *y2)` | Query the viewport in the requested units (0 NDC, 1 inches, 2 mm, 3 pixels). |
| `void cpgqwin(float *x1, float *x2, float *y1, float *y2)` | Query the world-coordinate window. |
| `void cpgqvsz(int units, float *x1, float *x2, float *y1, float *y2)` | Query the physical size of the view surface in the requested units (0–3 as above). |
| `void cpgqpos(float *x, float *y)` | Query the current pen position in world coordinates. |
| `void cpgqid(int *id)` | Query the identifier of the currently selected device. |
| `void cpgqclp(int *state)` | Query the clipping state (1 = clipping enabled). |

### 3. Attributes and their queries

| Function | Description |
|---|---|
| `void cpgsch(float size)` | Set the character height as a multiple of the default (default 1.0 ≈ 1/40 of the smaller view-surface dimension). |
| `void cpgscf(int font)` | Select the character font: 1 normal, 2 roman, 3 italic, 4 script. |
| `void cpgsci(int ci)` | Select the colour index for subsequent drawing. |
| `void cpgslw(int lw)` | Set the line width in units of 0.005 inch (1–201; 1 = thinnest). |
| `void cpgsls(int ls)` | Set the line style: 1 solid, 2 dashed, 3 dot-dash, 4 dotted, 5 dash-dot-dot-dot. |
| `void cpgsfs(int fs)` | Set the fill style: 1 solid, 2 outline, 3 hatched, 4 cross-hatched. |
| `void cpgsah(int fs, float angle, float barb)` | Set the arrow-head style: `fs = 1` filled, `2` outline; `angle` is the acute point angle in degrees; `barb` is the fraction cut from the back (0 = triangle, 1 = open). |
| `void cpgshs(float angle, float sepn, float phase)` | Set the hatch style: line angle in degrees, spacing in percent of the smaller view-surface dimension, and phase 0–1. |
| `void cpgstbg(int tbci)` | Set the text background colour index; `-1` means transparent (default). |
| `void cpgscir(int icilo, int icihi)` | Set the colour index range used by the image routines. |
| `void cpgsitf(int itf)` | Set the image transfer function: 0 linear, 1 logarithmic, 2 square-root. |
| `void cpgscr(int ci, float cr, float cg, float cb)` | Define colour index `ci` with RGB components in 0–1 (NTSC luminance on monochrome devices). |
| `void cpgshls(int ci, float ch, float cl, float cs)` | Define colour index `ci` in HLS: hue in degrees (red 120, green 240, blue 0), lightness and saturation in 0–1. |
| `void cpgscrn(int ci, const char *name, int *ier)` | Define index `ci` by name from `rgb.txt`; `ier` receives 0 on success and 1 if the name/file is not found. |
| `void cpgqch(float *size)` | Query the character-height scale factor. |
| `void cpgqcf(int *font)` | Query the current font number. |
| `void cpgqci(int *ci)` | Query the current colour index. |
| `void cpgqcr(int ci, float *cr, float *cg, float *cb)` | Query the RGB representation of colour index `ci`. |
| `void cpgqls(int *ls)` | Query the line style. |
| `void cpgqlw(int *lw)` | Query the line width. |
| `void cpgqfs(int *fs)` | Query the fill style. |
| `void cpgqah(int *fs, float *angle, float *barb)` | Query the arrow-head style. |
| `void cpgqhs(float *angle, float *sepn, float *phase)` | Query the hatch style. |
| `void cpgqtbg(int *tbci)` | Query the text background index. |
| `void cpgqcir(int *icilo, int *icihi)` | Query the image colour-index range. |
| `void cpgqitf(int *itf)` | Query the image transfer function. |
| `void cpgqcol(int *ci1, int *ci2)` | Query the full colour-index range supported by the device. |
| `void cpgqcs(int units, float *xch, float *ych)` | Query character height in units 0 NDC, 1 inches, 2 mm, 3 pixels, 4 world coordinates. |

When native text is enabled (`PGPLOT_NATIVE_TEXT=1`) on `/PDF` or
`/PS`, fonts 1–4 map to Helvetica, Times-Roman, Times-Italic and
Times-BoldItalic respectively; other devices keep the Hershey fonts.

### 4. Drawing primitives

| Function | Description |
|---|---|
| `void cpgmove(float x, float y)` | Move the pen to (`x`,`y`) without drawing. |
| `void cpgdraw(float x, float y)` | Draw a line from the current pen position to (`x`,`y`). |
| `void cpgline(int n, const float *xpts, const float *ypts)` | Draw a polyline through `n` points. |
| `void cpgpt(int n, const float *xpts, const float *ypts, int symbol)` | Draw `n` graph markers of one symbol type. |
| `void cpgpt1(float xpt, float ypt, int symbol)` | Draw a single graph marker. |
| `void cpgpnts(int n, const float *x, const float *y, const int *symbol, int ns)` | Draw `n` markers whose symbol codes are supplied per point. |
| `void cpgpoly(int n, const float *xpts, const float *ypts)` | Draw/fill a polygon using the current fill-area attributes. |
| `void cpgrect(float x1, float x2, float y1, float y2)` | Draw/fill an axis-aligned rectangle using the fill-area attributes. |
| `void cpgcirc(float xcent, float ycent, float radius)` | Draw/fill a circle using the fill-area attributes. |
| `void cpgeras(void)` | Erase the entire view surface (fills with colour index 0). |
| `void cpgarro(float x1, float y1, float x2, float y2)` | Draw an arrow from (`x1`,`y1`) to (`x2`,`y2`) using the current arrow-head style. |

Marker symbols for `cpgpt`/`cpgpt1`/`cpgpnts`:

| Symbol | Meaning |
|---|---|
| `-1`, `-2` | single dot of the current line width |
| `-3 … -31` | regular polygon with `abs(symbol)` edges, filled per fill style |
| `0 … 31` | standard PGPLOT marker symbols |
| `32 … 127` | ASCII character in the current font |
| `> 127` | Hershey symbol number |

### 5. Text

| Function | Description |
|---|---|
| `void cpgtext(float x, float y, const char *text)` | Write horizontal, left-justified text at world position (`x`,`y`). |
| `void cpgptxt(float x, float y, float angle, float fjust, const char *text)` | Write text at an arbitrary angle; `fjust` is the fractional horizontal justification (0 left, 0.5 centre, 1 right). |
| `void cpgmtxt(const char *side, float disp, float coord, float fjust, const char *text)` | Write text relative to a viewport edge (`B`, `L`, `T`, `R`); `disp` is the displacement in character heights, `coord` the position along the edge (0–1), `fjust` the justification. |
| `void cpglab(const char *xlbl, const char *ylbl, const char *toplbl)` | Write the standard x, y and top labels for the current viewport. |
| `void cpglen(int units, const char *string, float *xl, float *yl)` | Return the length of a string in x and y in units 0 NDC, 1 inches, 2 mm, 3 pixels, 4 world, 5 fraction of the current viewport size. |
| `void cpgqtxt(float x, float y, float angle, float fjust, const char *text, float *xbox, float *ybox)` | Return the four corners of the bounding box of a text string (`xbox[0..3]`, `ybox[0..3]`, counterclockwise from the lower-left). |
| `void cpgnumb(int mm, int pp, int form, char *string, int *string_length)` | Format the number `mm × 10^pp` into a plottable string; `form = 0` automatic, 1 decimal, 2 exponential. Returns the used length. |

Text strings accept the escape sequences listed in
[Text escape sequences](#text-escape-sequences).

### 6. Axes and annotation

| Function | Description |
|---|---|
| `void cpgaxis(const char *opt, float x1, float y1, float x2, float y2, float v1, float v2, float step, int nsub, float dmajl, float dmajr, float fmin, float disp, float orient)` | Draw a labelled axis from (`x1`,`y1`) to (`x2`,`y2`) with values `v1`–`v2`. `opt`: `L` logarithmic, `N` numeric labels, `1`/`2` force decimal/exponential labels. `step` is the major interval, `nsub` the minor subdivisions, `dmajl`/`dmajr` tick lengths (character heights), `fmin` the first labelled value, `disp` the label displacement and `orient` the label angle. |
| `void cpgbox(const char *xopt, float xtick, int nxsub, const char *yopt, float ytick, int nysub)` | Draw a labelled frame/axes around the viewport. Option letters: `A` axis, `B` bottom/left edge, `C` top/right edge, `G` grid, `I` inverted ticks, `L` logarithmic labels, `M` labels on the opposite side, `N` numeric labels, `P` projecting major ticks, `S` subticks, `T` major ticks, `V` vertical y labels. A zero tick interval is chosen automatically. |
| `void cpgtbox(const char *xopt, float xtick, int nxsub, const char *yopt, float ytick, int nysub)` | Like `cpgbox` but labels are formatted as time (DD HH MM SS.S); the option letters are the same. |
| `void cpgtick(float x1, float y1, float x2, float y2, float v, float tikl, float tikr, float disp, float orient, const char *str)` | Draw one tick mark at fraction `v` along the axis line, with left/right lengths `tikl`/`tikr` (character heights) and an optional label at displacement `disp`, rotated by `orient` degrees. |
| `float cpgrnd(float x, int *nsub)` | Return the smallest “round” number (1, 2 or 5 × 10ⁿ) greater than `x`; `nsub` receives a suitable subdivision count (2 or 5). |
| `void cpgrnge(float x1, float x2, float *xlo, float *xhi)` | Choose round axis limits that enclose `x1`–`x2`. |

### 7. Error bars

| Function | Description |
|---|---|
| `void cpgerr1(int dir, float x, float y, float e, float t)` | Draw a single error bar at (`x`,`y`): `dir = 1` horizontal, 2 vertical; `e` is the half-length and `t` the terminator length in character heights (0 = no terminator). |
| `void cpgerrb(int dir, int n, const float *x, const float *y, const float *e, float t)` | Draw `n` error bars in direction `dir` (1 horizontal, 2 vertical). |
| `void cpgerrx(int n, const float *x1, const float *x2, const float *y, float t)` | Draw `n` horizontal error bars from `x1[i]` to `x2[i]` at `y[i]`. |
| `void cpgerry(int n, const float *x, const float *y1, const float *y2, float t)` | Draw `n` vertical error bars from `y1[i]` to `y2[i]` at `x[i]`. |

### 8. Cursor and interactive input

| Function | Description |
|---|---|
| `int cpgcurs(float *x, float *y, char *ch_scalar)` | Read the cursor position (world coordinates) and one character from the keyboard. Returns 1 on success. |
| `int cpgband(int mode, int posn, float xref, float yref, float *x, float *y, char *ch_scalar)` | Cursor with an anchor. `mode`: 0 plain cursor, 1 line, 2 rectangle, 3 two horizontal lines, 4 two vertical lines, 5 horizontal line, 6 vertical line, 7 cross-hair. `posn = 1` places the cursor at (`x`,`y`) initially. Returns 1 on success; `ch` receives the typed character (NUL on error). |
| `void cpglcur(int maxpt, int *npt, float *x, float *y)` | Draw a polyline interactively with the cursor; returns the number of points and their world coordinates. |
| `void cpgncur(int maxpt, int *npt, float *x, float *y, int symbol)` | Mark points interactively with the cursor using `symbol`; returns the number of points. |
| `void cpgolin(int maxpt, int *npt, float *x, float *y, int symbol)` | Older equivalent of `cpgncur` retained for compatibility. |

Interactive devices in this rewrite: `/SDL`, `/XWINDOW`, `/XSERVE`.

### 9. Histograms and binning

| Function | Description |
|---|---|
| `void cpgbin(int nbin, const float *x, const float *data, Logical center)` | Draw a histogram of already-binned data; `center` selects whether `x[i]` is the bin centre (true) or its lower edge (false). |
| `void cpghist(int n, const float *data, float datmin, float datmax, int nbin, int pgflag)` | Bin `n` data values in `nbin` equal bins between `datmin` and `datmax` and draw the histogram. `pgflag = 0` starts a new plot (calls `cpgenv`), 1 uses the current viewport, 2/3 use a filled style, 4/5 draw a simple line as `cpgbin`. |
| `void cpghi2d(const float *data, int nxv, int nyv, int ix1, int ix2, int iy1, int iy2, const float *x, int ioff, float bias, Logical center, float *ylims)` | Draw cross-sections through a 2-D array as hidden-line histograms, optionally slanted (`ioff`) and offset (`bias`). `center` selects bin-centre or bin-edge abscissae; `ylims` receives the y limits actually used. |

`cpghist` ignores values `< datmin` or `>= datmax`; `nbin` may not
exceed 200.

### 10. Contours

All contour routines take a data array `A(idim,jdim)` and a six-element
transformation `tr`:

```
x = tr[0] + tr[1]*i + tr[2]*j
y = tr[3] + tr[4]*i + tr[5]*j
```

| Function | Description |
|---|---|
| `void cpgcont(const float *a, int idim, int jdim, int i1, int i2, int j1, int j2, const float *c, int nc, const float *tr)` | Draw contour lines by following each contour. With `nc > 0` the line style is chosen automatically (solid for positive levels, dashed for negative); with `nc < 0` the current style is used. |
| `void cpgcons(const float *a, int idim, int jdim, int i1, int i2, int j1, int j2, const float *c, int nc, const float *tr)` | Faster segment-oriented contour drawing; the absolute value of `nc` is used. Not suitable for pen plotters or dashed lines. |
| `void cpgconb(const float *a, int idim, int jdim, int i1, int i2, int j1, int j2, const float *c, int nc, const float *tr, float blank)` | `cpgcons` with blanking: array elements equal to `blank` are ignored, leaving gaps. |
| `void cpgconl(const float *a, int idim, int jdim, int i1, int i2, int j1, int j2, float c, const float *tr, const char *label, int intval, int minint)` | Label one contour level drawn by `cpgcont`; labels are placed every `intval` cells, starting in cell `minint`. |
| `void cpgconf(const float *a, int idim, int jdim, int i1, int i2, int j1, int j2, float c1, float c2, const float *tr)` | Shade the region between contour levels `c1` and `c2` using the current fill attributes. Call before drawing the contour lines. |

Contours are clipped at the viewport.  The `(i1:i2, j1:j2)` range must
lie inside the declared array dimensions.

### 11. Images, vectors and colour tables

| Function | Description |
|---|---|
| `void cpgimag(const float *a, int idim, int jdim, int i1, int i2, int j1, int j2, float a1, float a2, const float *tr)` | Draw a colour image. Values ≤ `a1` map to the lowest image colour index, values ≥ `a2` to the highest; the transfer function is set by `cpgsitf`. |
| `void cpgpixl(const int *ia, int idim, int jdim, int i1, int i2, int j1, int j2, float x1, float x2, float y1, float y2)` | Draw the integer array as solid-coloured pixel rectangles mapped onto the world rectangle (`x1`,`x2`,`y1`,`y2`); each element’s value is a colour index. |
| `void cpggray(const float *a, int idim, int jdim, int i1, int i2, int j1, int j2, float fg, float bg, const float *tr)` | Draw a greyscale image; the shade is `(a - bg)/(fg - bg)` clamped to 0–1, using the image colour-index range. |
| `void cpgvect(const float *a, const float *b, int idim, int jdim, int i1, int i2, int j1, int j2, float c, int nc, const float *tr, float blank)` | Draw a vector map from horizontal/vertical component arrays. `c` scales vector lengths (0 = automatic), `nc` selects head/base/centre positioning (<0/0/>0), `blank` marks missing values. |
| `void cpgctab(const float *l, const float *r, const float *g, const float *b, int nc, float contra, float bright)` | Install a colour table for `cpgimag`/`cpggray`/`cpgwedg`. `l` holds the brightness levels (0–1), `r`,`g`,`b` the colour components; `contra` and `bright` adjust contrast and brightness. |
| `void cpgwedg(const char *side, float disp, float width, float fg, float bg, const char *label)` | Draw an annotated colour/grey wedge along a viewport edge. `side[0]` is `B`, `L`, `T` or `R`; `side[1]` is `I` (image) or `G` (grey); `disp` is the distance in character heights, `width` the total wedge width; `fg`/`bg` are the same values passed to the image routine; `label` is optional. |

Image array element `A(i,j)` is placed at the world position given by
`tr`, exactly as for the contour routines.  Images are opaque and
obscure previously drawn graphics in their region.

### 12. General information

| Function | Description |
|---|---|
| `void cpgqinf(const char *item, char *value, int *value_length)` | Query general information. Accepted items: `VERSION`, `STATE`, `USER`, `NOW`, `DEVICE`, `FILE`, `TYPE`, `DEV/TYPE`, `HARDCOPY`, `TERMINAL`, `CURSOR`, `SCROLL`. Unknown items return `?`. `value_length` receives the significant length. |
| `void cpgqdt(int n, char *type, int *type_length, char *descr, int *descr_length, int *inter)` | Return the type code and description of the `n`-th available device type; `inter` is 1 for interactive devices. |
| `void cpgqndt(int *n)` | Return the number of available device types. |

## Text escape sequences

These are processed by the text engine for all devices:

| Escape | Meaning |
|---|---|
| `\\` | a literal backslash |
| `\u` | raise the following text (superscript) |
| `\d` | lower the following text (subscript) |
| `\b` | backspace over the previous character |
| `\fn` | normal font |
| `\fr` | roman font |
| `\fi` | italic font |
| `\fs` | script font |
| `\gX` | Greek letter, e.g. `\gG` = Γ, `\gg` = γ |
| `\mN` | marker symbol number `N` |
| `\x` | multiplication sign |
| `\.` | centred decimal point |
| `\(nnn)` | Hershey symbol number `nnn` |
| `\A` | Angstrom sign |
| `\fX` | select font by letter (`n`, `r`, `i`, `s`, upper or lower case) |

Subscripts and superscripts are terminated by the next `\d` or `\u`;
`\b` returns the pen to the previous character position.

## Fortran ABI

The library exports the original Fortran symbols, so existing
`.f`/`.f90` programs link and run unchanged:

- routine names are lowercase with a trailing underscore:
  `PGOPEN` → `pgopen_`, `GRTEXT` → `grtext_`;
- every scalar and array argument is passed **by reference**
  (a pointer to a 4-byte `REAL` or `INTEGER`);
- every `CHARACTER` argument has a hidden length appended after all
  explicit arguments.  In the gfortran ABI targeted here the length is
  a 4-byte `INTEGER`, one per character argument, in argument order;
- `LOGICAL` is a 4-byte integer, `.TRUE.` = 1;
- character values are blank-padded to their declared length; output
  strings should be trimmed (e.g. with `GRTRIM`) by the caller.

Example:

```fortran
      INTEGER ISTAT
      REAL X(100), Y(100)
      ISTAT = PGOPEN('plot.pdf/PDF')
      IF (ISTAT .LE. 0) STOP
      CALL PGENV(0.0, 10.0, -1.0, 1.0, 0, 0)
      CALL PGLAB('x', 'y', 'Fortran example')
      CALL PGLINE(100, X, Y)
      CALL PGCLOS
      END
```

Procedure arguments such as the `PLOT` callback of `PGCONX` are passed
as procedure addresses; the callback arguments follow the normal
Fortran by-reference convention.

## Driver interface

Device drivers implement one entry point with this signature
(`include/pgplot/driver.h`):

```c
typedef void (*pg_driver_fn)(const int *ifunc, float *rbuf, int *nbuf,
                             char *chr, int *lchr, int chr_cap,
                             const int *mode);
```

`ifunc` selects the operation; `rbuf`/`nbuf` carry floating-point
arguments and results; `chr`/`lchr` carry fixed-length character data;
`mode` selects the driver variant (`/PS`, `/CPS`, …).  The opcodes are:

| Opcode | Name | Purpose |
|---|---|---|
| 1 | `PG_DRV_DEVNAME` | return the device-type name |
| 2 | `PG_DRV_PHYSICAL` | physical extent and colour-index range |
| 3 | `PG_DRV_RESOLUTION` | device resolution (pixels/inch) |
| 4 | `PG_DRV_CAPABILITIES` | capability string |
| 5 | `PG_DRV_FILENAME` | default file name |
| 6 | `PG_DRV_DEFSIZE` | default physical size |
| 7 | `PG_DRV_DEFMISC` | default character size |
| 8 | `PG_DRV_SELECTPLOT` | select plot |
| 9 | `PG_DRV_OPEN` | open workstation |
| 10 | `PG_DRV_CLOSE` | close workstation |
| 11 | `PG_DRV_BEGINPIC` | begin picture/page |
| 12 | `PG_DRV_DRAWLINE` | draw a line segment |
| 13 | `PG_DRV_DRAWDOT` | draw a dot |
| 14 | `PG_DRV_ENDPIC` | end picture |
| 15 | `PG_DRV_SETCI` | set colour index |
| 16 | `PG_DRV_FLUSH` | flush output |
| 17 | `PG_DRV_CURSOR` | read cursor |
| 18 | `PG_DRV_ERASETEXT` | erase alpha text |
| 19 | `PG_DRV_SETLSTYLE` | set line style |
| 20 | `PG_DRV_POLYFILL` | polygon fill (vertex stream) |
| 21 | `PG_DRV_SETCREP` | set colour representation |
| 22 | `PG_DRV_SETLW` | set line width |
| 23 | `PG_DRV_ESCAPE` | driver-specific escape |
| 24 | `PG_DRV_FILLRECT` | fill rectangle |
| 26 | `PG_DRV_PIXELLINE` | image pixel line |
| 28 | `PG_DRV_MARKER` | draw marker |
| 29 | `PG_DRV_QCREP` | query colour representation |
| 30 | `PG_DRV_SCROLL` | scroll rectangle |
| 31 | `PG_DRV_TEXTGLYPH` | native text glyph (this rewrite) |

Capability-string positions used by the core:

| Position | Value | Meaning |
|---|---|---|
| 1 | `H`/`I` | hardcopy / interactive device |
| 2 | cursor type | `N` none, etc. |
| 3 | `D` | hardware dashed lines |
| 4 | `A` | hardware area fill |
| 5 | `T` | hardware thick lines |
| 6 | `R` | hardware rectangle fill |
| 7 | `N`/`P`/`Q` | image support (`N` = none; `P`/`Q` select the transfer strategy) |
| 9 | `Y` | colour-representation query supported |
| 10 | `M` | hardware markers |
| 11 | `S` | scroll supported |
| 12 | `T` | native text supported (this rewrite) |

The exhaustive driver semantics, including the native-text opcode 31
protocol, are documented in `include/pgplot/driver.h` and
[DESIGN.md](DESIGN.md) §4.3–4.4.

## Environment variables

| Variable | Purpose |
|---|---|
| `PGPLOT_DEV` | default device when `cpgopen` receives a blank string |
| `PGPLOT_TYPE` | default device type when the specification omits `/type` |
| `PGPLOT_FONT` | alternate `grfont.dat` font file |
| `PGPLOT_DIR` | directory searched for `grfont.dat`, `rgb.txt`, … |
| `PGPLOT_RGB` | alternate `rgb.txt` colour-name file |
| `PGPLOT_BACKGROUND`, `PGPLOT_FOREGROUND` | initial colour indices |
| `PGPLOT_DEBUG` | driver debug output (`/NULL` prints call counts) |
| `PGPLOT_NATIVE_TEXT` | outline/LaTeX text on capable drivers is the default; `0`/`NO` draws Hershey strokes (the `/LATEX` driver still needs `graphicx` in the document for rotated labels) |
| `PGPLOT_PNG_AA` | anti-aliased RGBA engine for `/PNG` (default 1; `0` keeps the original indexed-palette output) |
| `PGPLOT_PNG_SUPERSAMPLE` | `/PNG` supersampling factor 1–4 (default 1); 2 renders at 2×2 and downsamples with Lanczos-3 |
| `PGPLOT_PNG_GAMMA` | linear-light blending gamma for `/PNG` (default 2.2) |
| `PGPLOT_IMAGE_FILTER` | `linear`/`bilinear` enables bilinear image resampling (default nearest-neighbour, original behaviour) |
| `PGPLOT_SDL_REPLAY_SS` | supersampling factor 1–4 for the SDL resize replay (default 1, speed first) |
| `PGPLOT_SDL_VSYNC` | `0`/`NO` disables the SDL vblank wait (default vsync on) |
| `PGPLOT_PNG_AA` | `/PNG` renderer: `0`/`1` restores the legacy indexed-palette output (anti-aliased RGBA is the default) |
| `PGPLOT_FONT_FAMILY` | native-text font family for the raster drivers (default: Inter, auto-detected; any installed family name) |
| `PGPLOT_FONT_REGULAR`/`_BOLD`/`_ITALIC`/`_BOLD_ITALIC` | per-style TrueType files (pgscf 1/2/3/4); override the family |
| `PGPLOT_PNG_TTF` | single TrueType file serving all four styles (below the per-style vars) |
| `PGPLOT_PNG_WIDTH`/`HEIGHT` | `/PNG` logical size in pixels (default 1700x1360; dpi follows the width, physical width stays 10 in) |
| `PGPLOT_LATEX_IMAGE` | `/LATEX` image mode: unset/`1`/`vector` draws PGIMAG/PGGRAY as vector colour cells (needs `xcolor`); `raster` embeds a PNG (needs `graphicx`); `0` restores the two-colour behaviour that omits images |
| `PGPLOT_LATEX_MAXRECTS` | vector-cell budget for `/LATEX` images (default 18000; lower = coarser, higher = more TeX memory) |
| `PGPLOT_PS_*`, `PGPLOT_PDF_*`, `PGPLOT_PNG_*`, `PGPLOT_GIF_*`, `PGPLOT_PPM_*` | per-device size and colour options |
| `PGPLOT_XW_HOLD`, `PGPLOT_SDL_HOLD` | keep interactive windows open after `cpgclos` |

See the top-level README for the full device table and per-driver
options.
