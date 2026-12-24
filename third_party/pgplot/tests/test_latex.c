/* test_latex.c -- /LATEX vector image regression test.
 *
 * PGIMAG data must be written as vector colour cells inside the
 * picture environment (not as an omitted image or an external file).
 */
#include <cpgplot.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
    static const char *name = "latex_test.tex";
    static const char *dev = "latex_test.tex/latex";
    float tr[6] = { 0.0f, 1.0f, 0.0f, 0.0f, 0.0f, 1.0f };
    float a[4] = { 0.0f, 1.0f, 2.0f, 3.0f };
    char *buf;
    long len;
    FILE *f;
    int ok;

    if (cpgopen(dev) <= 0)
        return 1;
    cpgask(0);
    cpgenv(0.0f, 1.0f, 0.0f, 1.0f, 0, 0);
    cpgsvp(0.3f, 0.7f, 0.3f, 0.7f);
    cpgswin(0.0f, 1.0f, 0.0f, 1.0f);
    cpgimag(a, 2, 2, 1, 2, 1, 2, 0.0f, 3.0f, tr);
    cpgclos();

    f = fopen(name, "rb");
    if (f == NULL)
        return 1;
    fseek(f, 0, SEEK_END);
    len = ftell(f);
    fseek(f, 0, SEEK_SET);
    if (len <= 0) {
        fclose(f);
        remove(name);
        return 1;
    }
    buf = malloc((size_t)len + 1);
    if (buf == NULL) {
        fclose(f);
        remove(name);
        return 1;
    }
    if (fread(buf, 1, (size_t)len, f) != (size_t)len) {
        fclose(f);
        free(buf);
        remove(name);
        return 1;
    }
    fclose(f);
    buf[len] = '\0';

    ok = strstr(buf, "\\color[RGB]") != NULL &&
         strstr(buf, "\\rule") != NULL &&
         strstr(buf, "\\includegraphics") == NULL;
    free(buf);
    remove(name);
    if (!ok) {
        printf("latex: PGIMAG was not written as vector cells\n");
        return 1;
    }
    printf("latex: vector image test passed\n");
    return 0;
}
