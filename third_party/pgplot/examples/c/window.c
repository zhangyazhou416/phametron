/* window.c -- interactive window demo (CPGCURS).
 *
 * Opens /SDL by default (SDL2 window, no XQuartz needed on macOS).
 * Left-click / Return / any printable key to place a marker at the
 * cursor position; 'X' quits.
 *
 * Usage: example_window [device]
 *   The non-interactive fallback ("/null") exits immediately.
 */
#include <stdio.h>
#include <math.h>
#include <cpgplot.h>

int main(int argc, char **argv)
{
    const char *device = (argc > 1) ? argv[1] : "/sdl";
    float x, y;
    char ch;
    int npt = 0;

    if (cpgopen(device) <= 0) {
        fprintf(stderr, "window: cannot open device '%s'\n", device);
        return 1;
    }

    cpgenv(0.0f, 10.0f, 0.0f, 10.0f, 0, 0);
    cpglab("x", "y", "Click to place markers; 'X' quits");

    for (;;) {
        if (cpgcurs(&x, &y, &ch) == 0)
            break;                       /* no cursor on this device */
        if (ch == 'X' || ch == 'x' || ch == '\0')
            break;
        cpgpt1(x, y, 5);                 /* filled circle marker */
        npt++;
        printf("point %d: (%.2f, %.2f) key '%c'\n", npt, x, y, ch);
    }
    printf("window: %d point(s) marked\n", npt);

    cpgclos();
    return 0;
}
