/* test_native.c -- native (outline) text path.
 *
 * Runs with PGPLOT_NATIVE_TEXT=1 and checks that:
 *  - the PDF driver references a base-14 font and emits Tj operators;
 *  - the PostScript driver emits findfont/show and lists DocumentFonts;
 *  - the LaTeX driver (no native-text support) produces byte-identical
 *    output with and without the environment variable.
 */
/* setenv/unsetenv are POSIX, hidden by glibc under strict -std=c11. */
#define _POSIX_C_SOURCE 200809L

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
/* setenv/unsetenv are POSIX; the CRT equivalents live in stdlib.h.
 * Setting a variable to an empty value removes it, which covers the
 * overwrite=1 and removal uses below. */
#define setenv(name, value, overwrite) _putenv_s((name), (value))
#define unsetenv(name) _putenv_s((name), "")
#endif

#include <cpgplot.h>

static int file_has(const char *path, const char *needle)
{
    FILE *f = fopen(path, "rb");
    long sz;
    char *buf;
    size_t nl = strlen(needle), i;
    int found = 0;

    if (f == NULL)
        return 0;
    if (fseek(f, 0, SEEK_END) != 0) {
        fclose(f);
        return 0;
    }
    sz = ftell(f);
    if (sz < 0 || fseek(f, 0, SEEK_SET) != 0) {
        fclose(f);
        return 0;
    }
    buf = malloc((size_t)sz);
    if (buf == NULL) {
        fclose(f);
        return 0;
    }
    if (fread(buf, 1, (size_t)sz, f) != (size_t)sz) {
        free(buf);
        fclose(f);
        return 0;
    }
    fclose(f);
    for (i = 0; i + nl <= (size_t)sz; i++) {
        if (memcmp(buf + i, needle, nl) == 0) {
            found = 1;
            break;
        }
    }
    free(buf);
    return found;
}

static int files_equal(const char *pa, const char *pb)
{
    FILE *a = fopen(pa, "rb");
    FILE *b = fopen(pb, "rb");
    int ca, cb, same = 1;

    if (a == NULL || b == NULL) {
        if (a) fclose(a);
        if (b) fclose(b);
        return 0;
    }
    do {
        ca = fgetc(a);
        cb = fgetc(b);
        if (ca != cb) {
            same = 0;
            break;
        }
    } while (ca != EOF);
    fclose(a);
    fclose(b);
    return same;
}

int main(void)
{
    int ok = 1;

    setenv("PGPLOT_NATIVE_TEXT", "1", 1);

    /* PDF: base-14 font resource + text-showing operator. */
    if (cpgopen("native_test.pdf/pdf") <= 0)
        return 1;
    cpgsch(1.0f);
    cpgptxt(0.2f, 0.5f, 0.0f, 0.0f, "Native text");
    cpgclos();
    ok &= file_has("native_test.pdf", "/BaseFont /Helvetica");
    ok &= file_has("native_test.pdf", " Tj");

    /* PostScript: standard font selected and declared. */
    if (cpgopen("native_test.ps/ps") <= 0)
        return 1;
    cpgptxt(0.2f, 0.5f, 0.0f, 0.0f, "Native text");
    cpgclos();
    ok &= file_has("native_test.ps", "findfont");
    ok &= file_has("native_test.ps", "%%DocumentFonts: Helvetica");

    /* LaTeX has no native-text support: output must not change. */
    unsetenv("PGPLOT_NATIVE_TEXT");
    if (cpgopen("native_test_a.tex/latex") <= 0)
        return 1;
    cpgptxt(0.2f, 0.5f, 0.0f, 0.0f, "Fallback text");
    cpgclos();
    setenv("PGPLOT_NATIVE_TEXT", "1", 1);
    if (cpgopen("native_test_b.tex/latex") <= 0)
        return 1;
    cpgptxt(0.2f, 0.5f, 0.0f, 0.0f, "Fallback text");
    cpgclos();
    ok &= files_equal("native_test_a.tex", "native_test_b.tex");

    remove("native_test.pdf");
    remove("native_test.ps");
    remove("native_test_a.tex");
    remove("native_test_b.tex");

    if (!ok)
        fprintf(stderr, "native text test FAILED\n");
    return ok ? 0 : 1;
}
