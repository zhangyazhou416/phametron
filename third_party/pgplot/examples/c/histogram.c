/* histogram.c -- histogram of a pseudo-random sample (CPGHIST,
 * CPGBIN) with error bars (CPGERRB).
 *
 * Deterministic pseudo-random numbers (LCG) so output is reproducible.
 *
 * Usage: example_histogram [device]   (default /ps)
 */
#include <stdio.h>
#include <math.h>
#include <cpgplot.h>

#define NDATA 2000
#define NBIN 20

int main(int argc, char **argv)
{
    const char *device = (argc > 1) ? argv[1] : "/ps";
    static float data[NDATA];
    static float xmid[NBIN], count[NBIN], err[NBIN], xlo[NBIN], xhi[NBIN];
    unsigned long seed = 12345;
    float mean = 0.0f, var = 0.0f, datmin = -4.0f, datmax = 4.0f;
    int i, b;

    if (cpgopen(device) <= 0) {
        fprintf(stderr, "histogram: cannot open device '%s'\n", device);
        return 1;
    }

    /* Gaussian-ish sample by summing uniform LCG values. */
    for (i = 0; i < NDATA; i++) {
        float s = 0.0f;
        int k;
        for (k = 0; k < 12; k++) {
            seed = (seed * 1103515245UL + 12345UL) & 0x7fffffffUL;
            s += (float)(seed % 100000) / 100000.0f;
        }
        data[i] = s - 6.0f;               /* approx N(0, 1) */
        mean += data[i];
        var += data[i] * data[i];
    }
    mean /= NDATA;
    var = var / NDATA - mean * mean;

    /* Bin counts (same binning as PGHIST: [datmin, datmax) in NBIN bins). */
    for (b = 0; b < NBIN; b++) {
        count[b] = 0.0f;
        xlo[b] = datmin + (datmax - datmin) * (float)b / NBIN;
        xhi[b] = datmin + (datmax - datmin) * (float)(b + 1) / NBIN;
        xmid[b] = 0.5f * (xlo[b] + xhi[b]);
    }
    for (i = 0; i < NDATA; i++) {
        int k = (int)((data[i] - datmin) / (datmax - datmin) * NBIN);
        if (k >= 0 && k < NBIN)
            count[k] += 1.0f;
    }

    /* NOTE: cpghist with pgflag even calls cpgenv itself (starting a
     * new page), so call it FIRST; a user cpgenv before it would flush
     * an extra empty page. */
    cpgsci(4);
    cpghist(NDATA, data, datmin, datmax, NBIN, 0);
    cpgsci(2);
    for (b = 0; b < NBIN; b++)
        err[b] = sqrtf(count[b] > 0.0f ? count[b] : 1.0f);
    cpgerrb(2, NBIN, xmid, count, err, 0.0f);   /* upward bars only */
    cpgsci(1);
    cpglab("value", "count", "Histogram (CPGHIST) with error bars (CPGERRB)");

    printf("sample mean = %.3f  variance = %.3f\n", mean, var);

    cpgclos();
    return 0;
}
