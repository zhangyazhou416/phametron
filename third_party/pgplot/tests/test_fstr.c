/* test_fstr.c -- unit tests for the Fortran-CHARACTER-semantics helpers
 * (ports of grtrim.f, grtoup.f, gritoc.f, grctoi.f). */
#include "pgstr.h"

#include <stdio.h>
#include <string.h>

static int failures = 0;

#define CHECK(cond) do { \
    if (!(cond)) { \
        failures++; \
        printf("FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); \
    } \
} while (0)

static void test_grtrim(void)
{
    CHECK(grtrim_("abc  ", 5) == 3);
    CHECK(grtrim_("    ", 4) == 0);
    CHECK(grtrim_("", 0) == 0);
    CHECK(grtrim_(" a b ", 5) == 4);
    CHECK(grtrim_("abc", 3) == 3);
}

static void test_grtoup(void)
{
    char dst[16];
    memset(dst, '#', sizeof(dst));
    grtoup_(dst, "abcXYZ", 6, 6);
    CHECK(memcmp(dst, "ABCXYZ", 6) == 0);
    /* destination longer than source: pad with blanks */
    memset(dst, '#', sizeof(dst));
    grtoup_(dst, "ab", 6, 2);
    CHECK(memcmp(dst, "AB    ", 6) == 0);
    /* destination shorter than source: truncate */
    memset(dst, '#', sizeof(dst));
    grtoup_(dst, "abcdef", 4, 6);
    CHECK(memcmp(dst, "ABCD", 4) == 0);
    /* non-letters unchanged */
    memset(dst, '#', sizeof(dst));
    grtoup_(dst, "a1 z", 4, 4);
    CHECK(memcmp(dst, "A1 Z", 4) == 0);
}

static void test_gritoc(void)
{
    char buf[16];
    memset(buf, '*', sizeof(buf));
    CHECK(gritoc_((const int[]){0}, buf, 10) == 1);
    CHECK(memcmp(buf, "0", 1) == 0);

    memset(buf, '*', sizeof(buf));
    CHECK(gritoc_((const int[]){123}, buf, 10) == 3);
    CHECK(memcmp(buf, "123", 3) == 0);

    memset(buf, '*', sizeof(buf));
    CHECK(gritoc_((const int[]){-45}, buf, 10) == 3);
    CHECK(memcmp(buf, "-45", 3) == 0);

    memset(buf, '*', sizeof(buf));
    CHECK(gritoc_((const int[]){2147483647}, buf, 16) == 10);
    CHECK(memcmp(buf, "2147483647", 10) == 0);
}

static void test_grctoi(void)
{
    int i;
    /* Leading blanks are NOT skipped (faithful to grctoi.f): starting
     * at a blank means "no integer" -> 0. */
    i = 1;
    CHECK(grctoi_("  123abc", &i, 8) == 0);

    /* Start inside the digits. */
    i = 3;
    CHECK(grctoi_("  123abc", &i, 8) == 123);
    CHECK(i == 6);  /* points at the first non-digit */

    i = 1;
    CHECK(grctoi_("-45x", &i, 4) == -45);
    CHECK(i == 4);

    i = 1;
    CHECK(grctoi_("+7", &i, 2) == 7);
    CHECK(i == 3);

    i = 1;
    CHECK(grctoi_("abc", &i, 3) == 0);  /* no leading digit */

    i = 1;
    CHECK(grctoi_("", &i, 0) == 0);

    i = 5;
    CHECK(grctoi_("abc", &i, 3) == 0);  /* start beyond end */
}

static void test_pgstr(void)
{
    char dst[16];
    pgstr_assign(dst, 6, "ab", 2);
    CHECK(memcmp(dst, "ab    ", 6) == 0);
    pgstr_assign(dst, 3, "abcdef", 6);
    CHECK(memcmp(dst, "abc", 3) == 0);
    CHECK(pgstr_eq("FONT", 4, "FONT", 4) == 1);
    CHECK(pgstr_eq("FONT   ", 7, "FONT", 4) == 1);  /* blank-padded eq */
    CHECK(pgstr_eq("FONT", 4, "RGB", 3) == 0);
}

int main(void)
{
    test_grtrim();
    test_grtoup();
    test_gritoc();
    test_grctoi();
    test_pgstr();
    if (failures == 0) {
        printf("test_fstr: all ok\n");
        return 0;
    }
    printf("test_fstr: %d failure(s)\n", failures);
    return 1;
}
