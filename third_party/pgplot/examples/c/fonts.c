/* fonts.c -- the four PGPLOT character fonts (PGSCF).
 *
 * Usage: example_fonts [device]      (default /ps)
 *
 * Each PGPLOT font number selects a different glyph design.  On
 * capable drivers native (outline) text is the default: /PDF and /PS
 * use the Times faces, while the raster/window drivers use DejaVu via
 * FreeType.  Run with PGPLOT_NATIVE_TEXT=0 to see the original
 * Hershey stroke fonts, whose italic and script styles are the most
 * distinct from the normal font.
 */
#include <stdio.h>
#include <cpgplot.h>

int main(int argc, char **argv)
{
    const char *device = (argc > 1) ? argv[1] : "/ps";
    static const char *names[4] = {
        "1 normal", "2 roman", "3 italic", "4 script"
    };
    int i;
    float y;

    if (cpgopen(device) <= 0) {
        fprintf(stderr, "fonts: cannot open device '%s'\n", device);
        return 1;
    }

    cpgpap(8.0f, 0.6f);
    cpgenv(0.0f, 1.0f, 0.0f, 1.0f, 0, 0);

    cpgsch(1.6f);
    cpgptxt(0.04f, 0.90f, 0.0f, 0.0f,
            "PGPLOT character fonts (PGSCF)");

    cpgsch(1.0f);
    for (i = 1; i <= 4; i++) {
        y = 0.72f - 0.14f * (float)(i - 1);
        cpgscf(i);
        cpgptxt(0.04f, y, 0.0f, 0.0f, names[i - 1]);
        cpgptxt(0.22f, y, 0.0f, 0.0f,
                "The quick brown fox jumps over 1234567890");
    }

    cpgscf(1);
    cpgptxt(0.04f, 0.08f, 0.0f, 0.0f,
            "inline: \\fn normal \\fr roman \\fi italic \\fs script");

    cpgclos();
    return 0;
}
