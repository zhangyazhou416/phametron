/* contour.c -- contour lines of a 2-D Gaussian (CPGCONT).
 *
 * Usage: example_contour [device]      (default /ps)
 *
 * The data array is column-major (Fortran order): A(i,j) lives at
 * a[(j-1)*idim + (i-1)].
 */
#include <stdio.h>
#include <math.h>
#include <cpgplot.h>

#define N 61

int main(int argc, char **argv)
{
    const char *device = (argc > 1) ? argv[1] : "/ps";
    static float a[N * N];
    float c[9];
    float tr[6] = { 0.0f, 1.0f / (N - 1), 0.0f,
                    0.0f, 0.0f, 1.0f / (N - 1) };
    int i, j;

    if (cpgopen(device) <= 0) {
        fprintf(stderr, "contour: cannot open device '%s'\n", device);
        return 1;
    }

    /* Two 2-D Gaussians. i, j are 1-based grid indices. */
    for (j = 1; j <= N; j++) {
        for (i = 1; i <= N; i++) {
            float x = (float)(i - 1) / (N - 1);
            float y = (float)(j - 1) / (N - 1);
            a[(j - 1) * N + (i - 1)] =
                expf(-((x - 0.35f) * (x - 0.35f) + (y - 0.6f) * (y - 0.6f))
                     / 0.02f)
                + 0.7f * expf(-((x - 0.7f) * (x - 0.7f) +
                                (y - 0.35f) * (y - 0.35f)) / 0.03f);
        }
    }
    for (i = 0; i < 9; i++)
        c[i] = 0.1f + 0.15f * (float)i;

    cpgenv(0.0f, 1.0f, 0.0f, 1.0f, 0, 0);
    cpglab("x", "y", "Contour plot (CPGCONT)");

    cpgslw(2);
    cpgcont(a, N, N, 1, N, 1, N, c, 9, tr);
    cpgslw(1);

    cpgclos();
    return 0;
}
