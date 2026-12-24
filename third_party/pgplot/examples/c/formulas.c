/* formulas.c -- formula-like labels: PGPLOT's TeX-style markup.
 *
 * Usage: example_formulas [device]
 *   The device defaults to "/ps" (writes pgplot.ps in the CWD).
 *   Try: example_formulas /png      -> pgplot.png
 *        example_formulas /xwindow  -> interactive window
 *
 * Markup used (decoded by the core text engine on every device):
 *   \gX        greek letter (e.g. \gT tau, \gP pi, \gn nu, \gW omega)
 *   \u ... \d  raise the baseline (superscript) / lower it (subscript)
 *   \fi \fr    italic / roman inline font switches
 *
 * The plotted curve is a damped oscillation,
 *   y(t) = A e^(-t/tau) cos(2 pi f0 t),
 * with the dashed envelope +-A e^(-t/tau); the same formula appears
 * in the title, the axis labels and an annotation.
 */
#include <stdio.h>
#include <math.h>
#include <cpgplot.h>

#define NPTS 401
#define TMAX 60.0f
#define AMP 10.0f
#define TAU 20.0f          /* damping time constant \gT */
#define FREQ 0.15f         /* natural frequency \gn0, Hz */
#define TWOPI 6.28318531f

int main(int argc, char **argv)
{
    const char *device = (argc > 1) ? argv[1] : "/ps";
    float x[NPTS], y[NPTS], env[NPTS];
    int i;

    for (i = 0; i < NPTS; i++) {
        x[i] = TMAX * (float)i / (float)(NPTS - 1);
        env[i] = AMP * expf(-x[i] / TAU);
        y[i] = env[i] * cosf(TWOPI * FREQ * x[i]);
    }

    if (cpgopen(device) <= 0) {
        fprintf(stderr, "formulas: cannot open device '%s'\n", device);
        return 1;
    }

    cpgpap(6.0f, 0.6f);
    cpgenv(0.0f, TMAX, -AMP, AMP, 0, 0);

    /* Title and axis labels carry the formula itself. */
    cpglab("t (s)",
           "y(t) = A\\fie\\u(-t/\\gT)\\d cos(2\\gpf\\d0\\u t)",
           "Damped oscillation:  y(t) = A\\fie\\u(-t/\\gT)\\d\\fr "
           "cos(2\\gp\\gnt)");

    /* Envelope +-A e^(-t/tau), dashed. */
    cpgsls(2);
    cpgsci(2);
    cpgline(NPTS, x, env);
    for (i = 0; i < NPTS; i++)
        env[i] = -env[i];
    cpgline(NPTS, x, env);
    cpgsci(1);
    cpgsls(1);

    /* The oscillation itself, a little thicker. */
    cpgslw(2);
    cpgline(NPTS, x, y);
    cpgslw(1);

    /* Annotations: greek constants and a subscripted frequency. */
    cpgsch(1.1);
    cpgtext(6.0f, 8.2f,
            "\\gT = 20 s,   \\gnt\\d0\\u = 0.15 Hz,   "
            "\\gW\\d0\\u = 2\\gp\\gnt\\d0\\u = 0.94 rad/s");
    cpgsci(2);
    cpgtext(6.0f, 6.4f, "\\frenvelope: A e\\u(-t/\\gT)\\d");
    cpgsch(1.0f);

    /* Footnote via cpgmtxt: a greek alphabet sample along the frame. */
    cpgmtxt("T", 1.4f, 0.0f, 0.0f,
            "\\ga\\gb\\gg\\gd\\ge\\gz\\gh\\gi\\gk\\gl\\gm\\gn "
            "\\go\\gp\\gr\\gs\\gt\\gu\\gf\\gx\\gq\\gw");

    cpgclos();
    return 0;
}
