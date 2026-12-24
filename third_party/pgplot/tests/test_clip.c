/* test_clip.c -- regression test for GRCLPL line clipping.
 *
 * GRCLPL takes the line end-points as Fortran input/output arguments
 * and must write the clipped coordinates back; grlin0/grlin3 draw the
 * values it returns.  A port that only clipped local copies made every
 * viewport clip a no-op (pav drew curves past the plot frame).
 */
#include <math.h>
#include <stdio.h>

#include "pgprot.h"     /* includes pgstate.h */

static int failures;

static void check(const char *name, float x0, float y0, float x1, float y1,
                  float ex0, float ey0, float ex1, float ey1, int evis)
{
    int vis = -1;
    float tol = 0.01f;

    grclpl_(&x0, &y0, &x1, &y1, &vis);
    if (vis != evis) {
        printf("FAIL %s: vis=%d expected %d\n", name, vis, evis);
        failures++;
        return;
    }
    if (!evis)
        return;
    if (fabsf(x0 - ex0) > tol || fabsf(y0 - ey0) > tol ||
        fabsf(x1 - ex1) > tol || fabsf(y1 - ey1) > tol) {
        printf("FAIL %s: got (%.2f,%.2f)-(%.2f,%.2f), "
               "expected (%.2f,%.2f)-(%.2f,%.2f)\n",
               name, x0, y0, x1, y1, ex0, ey0, ex1, ey1);
        failures++;
    }
}

int main(void)
{
    pg_gr.grcide = 1;
    GRXMIN(1) = 100.0f;
    GRXMAX(1) = 200.0f;
    GRYMIN(1) = 100.0f;
    GRYMAX(1) = 200.0f;

    /* Crosses the bottom, then the top edge. */
    check("vertical", 150.0f, 50.0f, 150.0f, 250.0f,
          150.0f, 100.0f, 150.0f, 200.0f, 1);
    /* Crosses the left, then the right edge. */
    check("horizontal", 50.0f, 150.0f, 250.0f, 150.0f,
          100.0f, 150.0f, 200.0f, 150.0f, 1);
    /* Diagonal through opposite corners. */
    check("diagonal", 0.0f, 0.0f, 300.0f, 300.0f,
          100.0f, 100.0f, 200.0f, 200.0f, 1);
    /* Entirely outside: no modification, not visible. */
    check("outside", 0.0f, 0.0f, 50.0f, 50.0f,
          0.0f, 0.0f, 50.0f, 50.0f, 0);
    /* Entirely inside: unchanged. */
    check("inside", 120.0f, 130.0f, 180.0f, 170.0f,
          120.0f, 130.0f, 180.0f, 170.0f, 1);

    if (failures == 0)
        printf("clip: all tests passed\n");
    return failures ? 1 : 0;
}
