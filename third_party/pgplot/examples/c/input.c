/* input.c -- mouse and keyboard input demo (CPGBAND / CPGCURS).
 *
 * Opens /SDL by default; pass another interactive device as argv[1]
 * (e.g. /xw).  The cursor driver returns mouse buttons as characters:
 * left = 'A', middle = 'D', right = 'X'; keyboard keys arrive as
 * typed.  CPGBAND's MODE selects the rubber-band feedback:
 *
 *   0 point only          1 line from anchor
 *   2 rectangle           3 two horizontal lines (anchor + cursor)
 *   4 two vertical lines  5 horizontal line through cursor
 *   6 vertical line       7 crosshair through cursor
 *
 * Modes 1-4 use two clicks: the first stores the anchor, the second
 * completes the selection.  Everything drawn is kept in a small list
 * and replayed after each event so the status line can be refreshed.
 *
 * Usage: example_input [device]
 */
#include <cpgplot.h>

#include <stdio.h>
#include <string.h>

#define MAX_SEL 128

enum sel_type {
    SEL_POINT, SEL_LINE, SEL_RECT, SEL_H2, SEL_V2,
    SEL_H, SEL_V, SEL_CROSS
};

typedef struct {
    int type;
    int ci;
    float x1, y1, x2, y2;
} selection;

static selection sels[MAX_SEL];
static int nsel;

static int band_mode = 3;
static int have_anchor;
static float anchor_x, anchor_y;
static char status[160];

static const char *mode_text(int m)
{
    switch (m) {
    case 0: return "point only";
    case 1: return "line from anchor";
    case 2: return "rectangle from anchor";
    case 3: return "two horizontal lines";
    case 4: return "two vertical lines";
    case 5: return "horizontal line through cursor";
    case 6: return "vertical line through cursor";
    case 7: return "crosshair through cursor";
    default: return "?";
    }
}

static void help(void)
{
    printf(
"Mouse:\n"
"  left    'A'  point, or anchor / finish for modes 1-4\n"
"  middle  'D'  place a marker\n"
"  right   'X'  place a marker (other colour)\n"
"Keyboard:\n"
"  0..7    CPGBAND mode (current: %d = %s)\n"
"  p       one CPGCURS pick\n"
"  c       clear the plot\n"
"  h       show this help\n"
"  q / Esc quit\n",
        band_mode, mode_text(band_mode));
}

static void add_selection(int type, int ci, float x1, float y1,
                          float x2, float y2)
{
    if (nsel >= MAX_SEL)
        return;
    sels[nsel].type = type;
    sels[nsel].ci = ci;
    sels[nsel].x1 = x1;
    sels[nsel].y1 = y1;
    sels[nsel].x2 = x2;
    sels[nsel].y2 = y2;
    nsel++;
}

static void draw_selection(const selection *s)
{
    int old;
    cpgqci(&old);
    cpgsci(s->ci);
    switch (s->type) {
    case SEL_POINT:
        cpgpt1(s->x1, s->y1, 5);
        break;
    case SEL_LINE:
        cpgmove(s->x1, s->y1);
        cpgdraw(s->x2, s->y2);
        break;
    case SEL_RECT: {
        float x1 = s->x1 < s->x2 ? s->x1 : s->x2;
        float x2 = s->x1 > s->x2 ? s->x1 : s->x2;
        float y1 = s->y1 < s->y2 ? s->y1 : s->y2;
        float y2 = s->y1 > s->y2 ? s->y1 : s->y2;
        cpgrect(x1, x2, y1, y2);
        break;
    }
    case SEL_H2:
        cpgmove(0.0f, s->y1);
        cpgdraw(10.0f, s->y1);
        cpgmove(0.0f, s->y2);
        cpgdraw(10.0f, s->y2);
        break;
    case SEL_V2:
        cpgmove(s->x1, 0.0f);
        cpgdraw(s->x1, 10.0f);
        cpgmove(s->x2, 0.0f);
        cpgdraw(s->x2, 10.0f);
        break;
    case SEL_H:
        cpgmove(0.0f, s->y1);
        cpgdraw(10.0f, s->y1);
        break;
    case SEL_V:
        cpgmove(s->x1, 0.0f);
        cpgdraw(s->x1, 10.0f);
        break;
    case SEL_CROSS:
        cpgmove(0.0f, s->y1);
        cpgdraw(10.0f, s->y1);
        cpgmove(s->x1, 0.0f);
        cpgdraw(s->x1, 10.0f);
        break;
    }
    cpgsci(old);
}

static void redraw(void)
{
    int i, old;
    cpgeras();
    cpgenv(0.0f, 10.0f, 0.0f, 10.0f, 0, 0);
    cpgsci(4);
    cpgbox("BCNST", 0.0f, 0, "BCNST", 0.0f, 0);
    cpgsci(1);
    cpglab("x", "y",
           "left = select/anchor, right & middle = mark, 0-7 = band mode, q = quit");

    for (i = 0; i < nsel; i++)
        draw_selection(&sels[i]);

    if (have_anchor) {
        cpgqci(&old);
        cpgsci(5);
        cpgpt1(anchor_x, anchor_y, 2);
        cpgsci(old);
    }

    cpgqci(&old);
    cpgsci(2);
    cpgsch(0.7f);
    cpgptxt(0.35f, 9.55f, 0.0f, 0.0f, status);
    cpgsci(old);
    cpgsch(1.0f);
}

static void push_band_result(float x, float y)
{
    switch (band_mode) {
    case 1:
        add_selection(SEL_LINE, 3, anchor_x, anchor_y, x, y);
        break;
    case 2:
        add_selection(SEL_RECT, 3, anchor_x, anchor_y, x, y);
        break;
    case 3:
        add_selection(SEL_H2, 3, anchor_x, anchor_y, x, y);
        break;
    case 4:
        add_selection(SEL_V2, 3, anchor_x, anchor_y, x, y);
        break;
    }
}

static void push_point_band(float x, float y, int ci)
{
    switch (band_mode) {
    case 5:
        add_selection(SEL_H, ci, x, y, 0.0f, 0.0f);
        break;
    case 6:
        add_selection(SEL_V, ci, x, y, 0.0f, 0.0f);
        break;
    case 7:
        add_selection(SEL_CROSS, ci, x, y, 0.0f, 0.0f);
        break;
    default:
        add_selection(SEL_POINT, ci, x, y, 0.0f, 0.0f);
        break;
    }
}

int main(int argc, char **argv)
{
    const char *device = (argc > 1) ? argv[1] : "/sdl";
    float x = 5.0f, y = 5.0f;
    char ch;

    if (cpgopen(device) <= 0) {
        fprintf(stderr, "input: cannot open device '%s'\n", device);
        return 1;
    }
    cpgask(0);

    sprintf(status, "mode %d: %s", band_mode, mode_text(band_mode));
    redraw();
    help();

    for (;;) {
        int use_mode = band_mode;

        /* For anchored modes the first click just picks the anchor,
         * so ask for a point cursor until one is set. */
        if (band_mode >= 1 && band_mode <= 4 && !have_anchor)
            use_mode = 0;

        if (cpgband(use_mode, 0, anchor_x, anchor_y, &x, &y, &ch) == 0) {
            fprintf(stderr, "input: this device has no cursor\n");
            break;
        }

        switch (ch) {
        case 'q':
        case 'Q':
        case 27: /* Esc */
            goto done;

        case 'h':
        case 'H':
            help();
            break;

        case 'c':
        case 'C':
            nsel = 0;
            have_anchor = 0;
            sprintf(status, "cleared; mode %d: %s",
                    band_mode, mode_text(band_mode));
            redraw();
            break;

        case '0':
        case '1':
        case '2':
        case '3':
        case '4':
        case '5':
        case '6':
        case '7':
            band_mode = ch - '0';
            have_anchor = 0;
            sprintf(status, "mode %d: %s", band_mode,
                    mode_text(band_mode));
            printf("band mode %d: %s\n", band_mode,
                   mode_text(band_mode));
            redraw();
            break;

        case 'p':
        case 'P': {
            float px = x, py = y;
            char pch = 0;
            if (cpgcurs(&px, &py, &pch)) {
                add_selection(SEL_POINT, 6, px, py, 0.0f, 0.0f);
                snprintf(status, sizeof(status),
                         "CPGCURS: (%.2f, %.2f) key '%c'",
                         px, py, pch ? pch : ' ');
                printf("cpgcurs: (%.2f, %.2f) key '%c'\n",
                       px, py, pch ? pch : ' ');
                redraw();
            }
            break;
        }

        case 'A': /* left button */
            if (band_mode >= 1 && band_mode <= 4) {
                if (!have_anchor) {
                    anchor_x = x;
                    anchor_y = y;
                    have_anchor = 1;
                    snprintf(status, sizeof(status),
                             "anchor (%.2f, %.2f) set; click to finish mode %d",
                             anchor_x, anchor_y, band_mode);
                } else {
                    push_band_result(x, y);
                    have_anchor = 0;
                    snprintf(status, sizeof(status),
                             "selected (%.2f, %.2f) with mode %d",
                             x, y, band_mode);
                }
            } else {
                push_point_band(x, y, 5);
                snprintf(status, sizeof(status),
                         "left click (%.2f, %.2f)", x, y);
            }
            printf("left:  (%.2f, %.2f)%s\n", x, y,
                   have_anchor ? " anchor" : "");
            redraw();
            break;

        case 'D': /* middle button */
            push_point_band(x, y, 4);
            snprintf(status, sizeof(status),
                     "middle click (%.2f, %.2f)", x, y);
            printf("middle:(%.2f, %.2f)\n", x, y);
            redraw();
            break;

        case 'X': /* right button */
            push_point_band(x, y, 2);
            snprintf(status, sizeof(status),
                     "right click (%.2f, %.2f)", x, y);
            printf("right: (%.2f, %.2f)\n", x, y);
            redraw();
            break;

        default:
            if (ch >= 32 && ch < 127) {
                snprintf(status, sizeof(status),
                         "key '%c' at (%.2f, %.2f)", ch, x, y);
                printf("key '%c' at (%.2f, %.2f)\n", ch, x, y);
                redraw();
            }
            break;
        }
    }

done:
    printf("%d selection(s)\n", nsel);
    cpgclos();
    return 0;
}
