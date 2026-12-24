/* line_plot.c -- the simplest PGPLOT example: a labelled sine curve.
 *
 * Usage: example_line_plot [device]
 *   The device defaults to "/ps" (writes pgplot.ps in the CWD).
 *   Try: example_line_plot /png     -> pgplot.png
 *        example_line_plot /sdl    -> interactive window (needs SDL2)
 *        example_line_plot /null   -> no output (benchmark / test)
 */
#include <stdio.h>
#include <math.h>
#include <cpgplot.h>

#define NPTS 101
#define TWOPI 6.28318531f

int main(int argc, char **argv)
{
    const char *device = (argc > 1) ? argv[1] : "/ps";
    float x[NPTS], y[NPTS];
    int i;

    if (cpgopen(device) <= 0) {
        fprintf(stderr, "line_plot: cannot open device '%s'\n", device);
        return 1;
    }

    /* Square viewport, world coordinates [0,2*pi] x [-1.2,1.2]. */
    cpgpap(6.0f, 1.0f);
    cpgenv(0.0f, TWOPI, -1.2f, 1.2f, 0, 0);
    cpglab("x", "sin(x)", "PGPLOT C11 rewrite: a simple line plot");

    for (i = 0; i < NPTS; i++) {
        x[i] = TWOPI * (float)i / (float)(NPTS - 1);
        y[i] = sinf(x[i]);
    }
    cpgsci(2);          /* red */
    cpgslw(2);          /* thicker line */
    cpgline(NPTS, x, y);

    /* Overlay the zero line in a second colour. */
    cpgsci(3);          /* green */
    cpgsls(2);          /* dashed */
    cpgmove(0.0f, 0.0f);
    cpgdraw(TWOPI, 0.0f);
    cpgsci(1);

    cpgclos();
    return 0;
}
