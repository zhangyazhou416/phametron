/* test_font.c -- smoke test for the Hershey font subsystem
 * (grsy00_ port: embedded data + file override). */
#include "pgfont.h"

#include <stdio.h>

int main(void)
{
    int defined = 0;
    int i;

    if (pg_font_ready())
        return 2;  /* must not be loaded before grsy00_ */

    grsy00_();
    if (!pg_font_ready())
        return 1;

    if (pg_font_.nc1 != 1 || pg_font_.nc2 != 3000) {
        printf("FAIL: nc1=%d nc2=%d\n", pg_font_.nc1, pg_font_.nc2);
        return 1;
    }
    /* INDEX is 1-based: Hershey number NC lives at index[NC-1]. */
    for (i = 0; i < PG_FONT_MAXCHR; i++)
        if (pg_font_.index[i] > 0)
            defined++;
    if (defined < 800) {
        printf("FAIL: only %d characters defined\n", defined);
        return 1;
    }
    /* Hershey 3000 is in the skipped range: must be undefined. */
    if (pg_font_.index[2999] != 0) {
        printf("FAIL: Hershey 3000 should be undefined\n");
        return 1;
    }
    /* Decode Hershey 1 (simplex roman 'A'): first word is the width
     * datum; coordinate pairs are packed x+64 in the high 7 bits and
     * y+64 in the low 7 bits, so both decode into [-64,64]. */
    {
        int off = pg_font_.index[0];
        int16_t w = pg_font_.buffer[off - 1];
        int x, y, k = 1;
        (void)w;
        for (;;) {
            int16_t word = pg_font_.buffer[off - 1 + k];
            k++;
            if (word == 0)
                break;  /* (-64,-64) pair packs to 0: end of glyph */
            x = word / 128 - 64;
            y = word % 128 - 64;
            if (x < -64 || x > 64 || y < -64 || y > 63) {
                printf("FAIL: glyph 1 coordinate out of range: %d,%d\n", x, y);
                return 1;
            }
            if (k > PG_FONT_MAXBUF - off)
                break;
        }
    }
    printf("test_font: ok (%d characters defined)\n", defined);
    return 0;
}
