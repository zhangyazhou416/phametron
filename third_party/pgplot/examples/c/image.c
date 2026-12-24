/* image.c -- image display with a rainbow colour table and colour
 * wedge (CPGIMAG, CPGCTAB, CPGWEDG).
 *
 * Usage: example_image [device]        (default /ps)
 *
 * The wedge is drawn on the right edge with disp+width <= 4 character
 * heights so it stays inside the default (cpgenv) view surface; a
 * bottom wedge with the same values would hang off the surface and be
 * clipped to a sliver.
 */
#include <stdio.h>
#include <math.h>
#include <cpgplot.h>

#define N 81

int main(int argc, char **argv)
{
    const char *device = (argc > 1) ? argv[1] : "/ps";
    static float a[N * N];
    float tr[6] = { 0.0f, 1.0f / (N - 1), 0.0f,
                    0.0f, 0.0f, 1.0f / (N - 1) };
    /* Colour table control points: (level, r, g, b). */
    static const float l[5] = { 0.0f, 0.25f, 0.5f, 0.75f, 1.0f };
    static const float r[5] = { 0.0f, 0.0f, 1.0f, 1.0f, 1.0f };
    static const float g[5] = { 0.0f, 1.0f, 1.0f, 0.0f, 0.0f };
    static const float b[5] = { 1.0f, 1.0f, 0.0f, 0.0f, 0.0f };
    float zmin = 1.0e30f, zmax = -1.0e30f;
    int i, j;

    if (cpgopen(device) <= 0) {
        fprintf(stderr, "image: cannot open device '%s'\n", device);
        return 1;
    }

    /* A wavy surface. */
    for (j = 1; j <= N; j++) {
        for (i = 1; i <= N; i++) {
            float x = (float)(i - 1) / (N - 1);
            float y = (float)(j - 1) / (N - 1);
            float v = sinf(9.0f * x) * cosf(7.0f * y)
                      + 0.5f * expf(-((x - 0.5f) * (x - 0.5f) +
                                      (y - 0.5f) * (y - 0.5f)) / 0.05f);
            a[(j - 1) * N + (i - 1)] = v;
            if (v < zmin) zmin = v;
            if (v > zmax) zmax = v;
        }
    }

    cpgenv(0.0f, 1.0f, 0.0f, 1.0f, 0, 0);
    cpglab("x", "y", "Image with colour wedge (CPGIMAG + CPGCTAB)");

    /* Install the rainbow table over the image colour range. */
    cpgctab(l, r, g, b, 5, 1.0f, 0.5f);
    cpgimag(a, N, N, 1, N, 1, N, zmin, zmax, tr);

    /* Colour bar along the right edge, using the same table via
     * PGWEDG.  disp+width must stay within the 4-character margin. */
    cpgwedg("RI", 1.5f, 2.0f, zmin, zmax, "value");

    cpgclos();
    return 0;
}
