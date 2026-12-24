/* multilang.c -- UTF-8 text: one plot labelled in several languages
 * and scripts.
 *
 * Usage: example_multilang [device]
 *   The device defaults to "/png" (writes pgplot.png in the CWD).
 *   Try: example_multilang /xwindow   (interactive)
 *
 * Scripts shown: Latin (English, Spanish, German), Greek, Cyrillic,
 * CJK ideographs, Kana and Hangul.  Glyph coverage comes from the
 * configured font family; when a script is missing from it, the
 * driver discovers a fallback face through fontconfig charset
 * matching (fc-match ':charset=4E2D' -> Noto Sans CJK SC here).
 * Characters with no glyph anywhere fall back to Hershey strokes,
 * which do not cover these scripts, so they render blank.
 */
#include <stdio.h>
#include <math.h>
#include <cpgplot.h>

#define NL 8

int main(int argc, char **argv)
{
    const char *device = (argc > 1) ? argv[1] : "/png";
    static const char *line[NL] = {
        "English:   Hello, PGPLOT!",
        "Espa\303\261ol:  \302\241Hola, se\303\261or \303\261!",
        "Deutsch:   Gr\303\266\303\237e und Stra\303\237e",
        "Fran\303\247ais: R\303\252ves cr\303\251atifs",
        "\320\240\321\203\321\201\321\201\320\272\320\270\320\271:  "
        "\320\237\321\200\320\270\320\262\320\265\321\202, \320\274\320\270\321\200!",
        "\316\225\316\273\316\273\316\267\316\275\316\271\316\272\316\254:  "
        "\316\223\316\265\316\271\316\254 \317\203\316\261\317\202!",
        "\344\270\255\346\226\207:  \344\275\240\345\245\275\357\274\214"
        "\344\270\226\347\225\214\357\274\201",
        "\346\227\245\346\234\254\350\252\236\343\201\250"
        "\355\225\234\352\265\255\354\226\264:  \343\201\223\343\202\223"
        "\343\201\253\343\201\241\343\201\257\357\274\201"
    };
    float x[101], y[101];
    int i, k;

    for (i = 0; i < 101; i++) {
        x[i] = (float)i * 0.01f;
        y[i] = sinf(2.0f * 3.14159265f * 2.0f * x[i]) *
               expf(-1.5f * x[i]);
    }

    if (cpgopen(device) <= 0) {
        fprintf(stderr, "multilang: cannot open device '%s'\n", device);
        return 1;
    }

    cpgpap(6.0f, 0.75f);
    cpgenv(0.0f, 1.0f, -1.1f, 1.1f, 0, 0);
    cpglab("x", "y = e\\u(-1.5x)\\d sin(4\\gpx)",
           "Multilingual:  Hello \344\270\226\347\225\214 \320\274\320\270\321\200 "
           "\316\223\316\265\316\271\316\251\343\201\223\343\202\223 \\gW");

    cpgslw(2);
    cpgsci(4);
    cpgline(101, x, y);
    cpgslw(1);
    cpgsci(1);

    /* One line per language, top to bottom. */
    cpgsch(1.35);
    for (k = 0; k < NL; k++)
        cpgtext(0.03f, 0.95f - 0.125f * (float)k, line[k]);
    cpgsch(1.0f);


    cpgclos();
    return 0;
}

