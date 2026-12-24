/* showcase.c -- high-detail composite demo.
 *
 * A Mandelbrot escape-time map drawn with a smooth 225-step rainbow,
 * overlaid with 30 fine contour levels and the escape orbit of one
 * point (dashed polyline), plus a right-edge colour wedge.  Exercises
 * the image, contour, polyline and wedge pipelines in one frame.
 *
 * Usage: example_showcase [device]     (default /ps)
 */
#include <stdio.h>
#include <math.h>
#include <cpgplot.h>

#define NX 311
#define NY 233
#define MAXIT 200

int main(int argc, char **argv)
{
    const char *device = (argc > 1) ? argv[1] : "/ps";
    static float a[NX * NY];
    static float orb_x[512], orb_y[512];
    /* pixel (i,j) -> world: Re = -2.15 + 3*i/(NX-1), Im = -1.22 + 2.44*j/(NY-1) */
    float tr[6] = { -2.15f, 3.0f / (NX - 1), 0.0f,
                    -1.22f, 0.0f, 2.44f / (NY - 1) };
    /* Dense colour-table control points: deep blue -> cyan -> green ->
     * yellow -> orange -> red -> magenta -> white. */
    static const float l[8] = { 0.0f, 0.14f, 0.29f, 0.43f, 0.57f,
                                0.71f, 0.86f, 1.0f };
    static const float r[8] = { 0.00f, 0.00f, 0.00f, 0.20f, 0.95f,
                                1.00f, 0.85f, 1.00f };
    static const float g[8] = { 0.00f, 0.35f, 0.75f, 0.95f, 0.90f,
                                0.45f, 0.10f, 0.85f };
    static const float b[8] = { 0.35f, 0.90f, 0.95f, 0.30f, 0.10f,
                                0.00f, 0.30f, 0.85f };
    float cmin, cmax, v;
    int i, j, n, norb;
    float cr, ci_, zr, zi, zr2, zi2;

    cmin = 1.0f;
    cmax = 0.0f;

    /* Escape time over c in [-2.15, 0.85] x [-1.22, 1.22]. */
    for (j = 0; j < NY; j++) {
        ci_ = -1.22f + 2.44f * (float)j / (float)(NY - 1);
        for (i = 0; i < NX; i++) {
            cr = -2.15f + 3.0f * (float)i / (float)(NX - 1);
            zr = 0.0f;
            zi = 0.0f;
            for (n = 0; n < MAXIT; n++) {
                zr2 = zr * zr;
                zi2 = zi * zi;
                if (zr2 + zi2 > 16.0f)
                    break;
                zi = 2.0f * zr * zi + ci_;
                zr = zr2 - zi2 + cr;
            }
            if (n >= MAXIT) {
                v = 0.0f;                       /* interior */
            } else {
                /* log-scaled iteration count: the busy boundary band
                 * spreads across the whole rainbow */
                v = logf(1.0f + (float)n) / logf(1.0f + 60.0f);
                if (v > 1.0f)
                    v = 1.0f;
            }
            a[j * NX + i] = v;
            if (v < cmin) cmin = v;
            if (v > cmax) cmax = v;
        }
    }

    /* Escape orbit of c = (-0.745, 0.113) (seahorse valley). */
    cr = -0.745f;
    ci_ = 0.113f;
    zr = 0.0f;
    zi = 0.0f;
    norb = 0;
    for (n = 0; n < 512; n++) {
        orb_x[norb] = zr;
        orb_y[norb] = zi;
        norb++;
        zr2 = zr * zr;
        zi2 = zi * zi;
        if (zr2 + zi2 > 16.0f)
            break;
        zi = 2.0f * zr * zi + ci_;
        zr = zr2 - zi2 + cr;
    }

    if (cpgopen(device) <= 0) {
        fprintf(stderr, "showcase: cannot open device '%s'\n", device);
        return 1;
    }

    cpgenv(-2.15f, 0.85f, -1.22f, 1.22f, 1, 0);
    cpglab("Re(c)", "Im(c)",
           "Mandelbrot escape time (CPGIMAG + CPGCONT + CPGWEDG)");

    /* Fine gradient over 225 image colour indices. */
    cpgscir(16, 240);
    cpgctab(l, r, g, b, 8, 1.0f, 0.5f);
    cpgimag(a, NX, NY, 1, NX, 1, NY, cmin, cmax, tr);

    /* 30 thin dark contour levels on top of the gradient. */
    {
        float lv[30];
        int k;
        for (k = 0; k < 30; k++)
            lv[k] = cmin + (cmax - cmin) * (float)(k + 1) / 31.0f;
        cpgslw(1);
        cpgsci(0);
        cpgcont(a, NX, NY, 1, NX, 1, NY, lv, -30, tr);
        cpgsci(1);
    }

    /* Escape orbit: dashed white polyline + start marker. */
    cpgsls(2);
    cpgslw(2);
    cpgline(norb, orb_x, orb_y);
    cpgsls(1);
    cpgslw(1);
    cpgpt1(orb_x[0], orb_y[0], 17);

    /* Colour wedge on the right edge, inside the 4-character margin. */
    cpgwedg("RI", 1.5f, 2.0f, cmin, cmax, "iterations");

    cpgclos();
    return 0;
}
