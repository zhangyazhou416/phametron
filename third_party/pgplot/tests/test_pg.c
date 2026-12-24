/* test_pg.c -- P2 acceptance: scripted PGPLOT session against /null,
 * printing every observable query result. Built twice by
 * tests/run_pg_match.sh: once against the new C library and once
 * against the ORIGINAL Fortran libpgplot; the two outputs must be
 * byte-identical (floats printed with %.6f).
 *
 * Uses only the Fortran ABI (gfortran convention: reference args,
 * trailing hidden string lengths), so the same binary source works
 * against both libraries. */
#include <math.h>
#include <stdio.h>
#include <string.h>

/* Fortran ABI prototypes (matching gfortran conventions). */
extern int   pgopen_(const char *, int);
extern void  pgclos_(void);
extern void  pgend_(void);
extern void  pgslct_(int *);
extern void  pgbbuf_(void);
extern void  pgebuf_(void);
extern void  pgpage_(void);
extern void  pgsubp_(int *, int *);
extern void  pgpap_(float *, float *);
extern void  pgsvp_(float *, float *, float *, float *);
extern void  pgvsiz_(float *, float *, float *, float *);
extern void  pgswin_(float *, float *, float *, float *);
extern void  pgsch_(float *);
extern void  pgsci_(int *);
extern void  pgslw_(int *);
extern void  pgsls_(int *);
extern void  pgscf_(int *);
extern void  pgsfs_(int *);
extern void  pgsah_(int *, float *, float *);
extern void  pgshs_(float *, float *, float *);
extern void  pgstbg_(int *);
extern void  pgsclp_(int *);
extern void  pgscir_(int *, int *);
extern void  pgsitf_(int *);
extern void  pgqci_(int *);
extern void  pgqlw_(int *);
extern void  pgqls_(int *);
extern void  pgqch_(float *);
extern void  pgqcf_(int *);
extern void  pgqfs_(int *);
extern void  pgqah_(int *, float *, float *);
extern void  pgqhs_(float *, float *, float *);
extern void  pgqtbg_(int *);
extern void  pgqclp_(int *);
extern void  pgqcir_(int *, int *);
extern void  pgqitf_(int *);
extern void  pgqvp_(int *, float *, float *, float *, float *);
extern void  pgqwin_(float *, float *, float *, float *);
extern void  pgqvsz_(int *, float *, float *, float *, float *);
extern void  pgqpos_(float *, float *);
extern void  pgqid_(int *);
extern void  pgqinf_(const char *, char *, int *, int, int);
extern void  pgqdt_(int *, char *, int *, char *, int *, int *, int, int);
extern void  pgqndt_(int *);
extern void  pgtext_(const float *, const float *, const char *, int);
extern void  pgptxt_(const float *, const float *, const float *,
                     const float *, const char *, int);
extern void  pglab_(const char *, const char *, const char *,
                    int, int, int);
extern void  pgmtxt_(const char *, const float *, const float *,
                     const float *, const char *, int, int);
extern void  pgnumb_(const int *, const int *, const int *,
                     char *, int *, int);
extern void  pgline_(const int *, const float *, const float *);
extern void  pgmove_(const float *, const float *);
extern void  pgdraw_(const float *, const float *);
extern void  pgpt_(const int *, const float *, const float *, const int *);
extern void  pgpt1_(const float *, const float *, const int *);
extern void  pgpoly_(const int *, const float *, const float *);
extern void  pghtch_(const int *, const float *, const float *, const float *);
extern void  pgrect_(const float *, const float *, const float *, const float *);
extern void  pgeras_(void);
extern void  pgcont_(const float *, const int *, const int *,
                     const int *, const int *, const int *, const int *,
                     const float *, const int *, const float *);

static void pstr(const char *key, const char *buf, int len)
{
    printf("%s=[%.*s]\n", key, len, buf);
}

static void pqinf(const char *item, int ilen)
{
    char value[128];
    int length = 0;
    int i;
    pgqinf_(item, value, &length, ilen, (int)sizeof(value));
    /* canonicalize trailing blanks (Fortran pads to buffer size) */
    for (i = (int)sizeof(value) - 1; i >= length; i--)
        if (i >= 0 && i < (int)sizeof(value))
            value[i] = '\0';
    pstr(item, value, length);
}

int main(int argc, char **argv)
{
    int id, i, n;
    setvbuf(stdout, NULL, _IONBF, 0);
    float f1, f2, f3, f4;
    char buf[128];
    int len;
    const char *dev = argc > 1 ? argv[1] : "/null";

    /* ---- open ---- */
    id = pgopen_(dev, (int)strlen(dev));
    printf("pgopen=%d\n", id);

    pqinf("VERSION", 7);
    pqinf("STATE", 5);
    pqinf("DEV/TYPE", 8);
    pqinf("DEVICE", 6);
    pqinf("FILE", 4);
    pqinf("TYPE", 4);
    pqinf("HARDCOPY", 8);
    pqinf("CURSOR", 6);
    pqinf("SCROLL", 6);
    pqinf("TERMINAL", 8);

    pgqndt_(&n);
    printf("pgqndt=%d\n", n);
    {
        char type[16], descr[64];
        int tlen = 0, dlen = 0, inter = -1;
        /* locate the NULL slot dynamically: device numbering depends on
         * the ported driver set (original numbering is configure-time
         * dependent too) */
        for (i = 1; i <= n; i++) {
            char t[16];
            int tl;
            memset(t, 0, sizeof(t));
            pgqdt_(&i, t, &tl, descr, &dlen, &inter,
                   (int)sizeof(t), (int)sizeof(descr));
            if (tl == 5 && strncmp(t, "/NULL", 5) == 0)
                break;
        }
        tlen = 0; dlen = 0; inter = -1;
        memset(type, 0, sizeof(type));
        memset(descr, 0, sizeof(descr));
        pgqdt_(&i, type, &tlen, descr, &dlen, &inter,
               (int)sizeof(type), (int)sizeof(descr));
        printf("pgqdt: tlen=%d dlen=%d inter=%d\n", tlen, dlen, inter);
        pstr("pgqdt.type", type, tlen);
        pstr("pgqdt.descr", descr, dlen);
    }

    /* ---- attributes: set then query ---- */
    i = 2;  pgsci_(&i);   pgqci_(&i);   printf("ci=%d\n", i);
    i = 3;  pgslw_(&i);   pgqlw_(&i);   printf("lw=%d\n", i);
    i = 3;  pgsls_(&i);   pgqls_(&i);   printf("ls=%d\n", i);
    f1 = 2.5f; pgsch_(&f1); pgqch_(&f1); printf("ch=%.6f\n", f1);
    i = 2;  pgscf_(&i);   pgqcf_(&i);   printf("cf=%d\n", i);
    i = 3;  pgsfs_(&i);   pgqfs_(&i);   printf("fs=%d\n", i);
    i = 1; f1 = 45.0f; f2 = 0.3f;
    pgsah_(&i, &f1, &f2); pgqah_(&i, &f1, &f2);
    printf("ah=%d %.6f %.6f\n", i, f1, f2);
    f1 = 30.0f; f2 = 2.0f; f3 = 0.5f;
    pgshs_(&f1, &f2, &f3); pgqhs_(&f1, &f2, &f3);
    printf("hs=%.6f %.6f %.6f\n", f1, f2, f3);
    i = 2;  pgstbg_(&i);  pgqtbg_(&i);  printf("tbci=%d\n", i);
    { int lo = 16, hi = 100; pgscir_(&lo, &hi); }
    pgqcir_(&i, &n); printf("cir=%d %d\n", i, n);
    i = 1;  pgsitf_(&i);  pgqitf_(&i);  printf("itf=%d\n", i);
    i = 0;  pgsclp_(&i);  pgqclp_(&i);  printf("clp=%d\n", i);
    i = 1;  pgsclp_(&i);  pgqclp_(&i);  printf("clp=%d\n", i);

    /* ---- viewport/window in all four unit systems ---- */
    f1 = 0.1f; f2 = 0.9f; f3 = 0.2f; f4 = 0.8f;
    pgsvp_(&f1, &f2, &f3, &f4);
    for (i = 0; i <= 3; i++) {
        pgqvp_(&i, &f1, &f2, &f3, &f4);
        printf("vp%d=%.6f %.6f %.6f %.6f\n", i, f1, f2, f3, f4);
    }
    f1 = 0.0f; f2 = 10.0f; f3 = 0.0f; f4 = 20.0f;
    pgswin_(&f1, &f2, &f3, &f4);
    pgqwin_(&f1, &f2, &f3, &f4);
    printf("win=%.6f %.6f %.6f %.6f\n", f1, f2, f3, f4);
    for (i = 0; i <= 3; i++) {
        pgqvsz_(&i, &f1, &f2, &f3, &f4);
        printf("vsz%d=%.6f %.6f %.6f %.6f\n", i, f1, f2, f3, f4);
    }
    pgqpos_(&f1, &f2);
    printf("pos=%.6f %.6f\n", f1, f2);
    pgqid_(&i);
    printf("pgid=%d\n", i);

    /* ---- panels and page advance ---- */
    i = 2; n = 3;
    pgsubp_(&i, &n);
    { int u = 0; pgqvp_(&u, &f1, &f2, &f3, &f4); }
    printf("subp vp=%.6f %.6f %.6f %.6f\n", f1, f2, f3, f4);
    pgpage_();
    { int u = 0; pgqvp_(&u, &f1, &f2, &f3, &f4); }
    printf("page1 vp=%.6f %.6f %.6f %.6f\n", f1, f2, f3, f4);
    pgpage_();
    { int u = 0; pgqvp_(&u, &f1, &f2, &f3, &f4); }
    printf("page2 vp=%.6f %.6f %.6f %.6f\n", f1, f2, f3, f4);

    /* ---- paper size ---- */
    f1 = 8.0f; f2 = 0.5f;
    pgpap_(&f1, &f2);
    { int u = 1; pgqvsz_(&u, &f1, &f2, &f3, &f4); }
    printf("pap vsz1=%.6f %.6f %.6f %.6f\n", f1, f2, f3, f4);

    /* ---- P3 drawing sequence (driver call counts compared via
     * PGPLOT_DEBUG on the NULL device) ---- */
    {
        float dx[7] = { 1.0f, 3.0f, 5.0f, 7.0f, 9.0f, 12.0f, -1.0f };
        float dy[7] = { 1.0f, 8.0f, 3.0f, 9.0f, 4.0f,  2.0f,  5.0f };
        float px[4] = { 2.0f, 8.0f, 6.0f, 4.0f };
        float py[4] = { 2.0f, 2.0f, 8.0f, 6.0f };
        int seven = 7, four = 4, sym = -1, sym1 = 1;
        f1 = 1.0f; f2 = 1.0f;
        pgmove_(&f1, &f2);
        f1 = 4.0f; f2 = 6.0f;
        pgdraw_(&f1, &f2);
        pgline_(&seven, dx, dy);          /* crosses the window edge */
        pgpt_(&seven, dx, dy, &sym);      /* dots via GRDOT1 */
        pgpt_(&four, px, py, &sym1);      /* Hershey markers via GRMKER */
        i = 2;  pgsfs_(&i);               /* outline */
        pgpoly_(&four, px, py);
        i = 1;  pgslw_(&i);
        i = 3;  pgsls_(&i);               /* software dash */
        i = 3;  pgsfs_(&i);               /* hatch 0 deg */
        pgpoly_(&four, px, py);
        i = 4;  pgsfs_(&i);               /* hatch 0+90 deg */
        pgpoly_(&four, px, py);
        i = 1;  pgsfs_(&i);               /* solid fill via GRFA */
        pgpoly_(&four, px, py);
        i = 1;  pgsls_(&i);
        pgeras_();
        pgrect_((const float[]){2.0f}, (const float[]){9.0f},
                (const float[]){3.0f}, (const float[]){7.0f});
        pgpt1_((const float[]){5.0f}, (const float[]){5.0f}, &sym);
    }

    /* ---- contour (PGCONT): closed rings and edge-crossing lines ---- */
    {
        float z[11 * 11];
        float c[2] = { 0.25f, 0.50f };
        float tr[6] = { 1.0f, 0.8f, 0.0f, 1.0f, 0.0f, 0.8f };
        int idim = 11, jdim = 11, i1 = 1, i2 = 11, j1 = 1, j2 = 11;
        int nc = 2, ii, jj;
        for (jj = 1; jj <= jdim; jj++) {
            for (ii = 1; ii <= idim; ii++) {
                float x = (float)(ii - 1) / 10.0f;
                float y = (float)(jj - 1) / 10.0f;
                z[(jj - 1) * idim + (ii - 1)] =
                    expf(-((x - 0.35f) * (x - 0.35f) +
                           (y - 0.60f) * (y - 0.60f)) / 0.02f) +
                    0.7f * expf(-((x - 0.70f) * (x - 0.70f) +
                                  (y - 0.35f) * (y - 0.35f)) / 0.03f);
            }
        }
        pgcont_(z, &idim, &jdim, &i1, &i2, &j1, &j2, c, &nc, tr);
    }

    /* ---- buffering (no observable state, but exercises paths) ---- */
    pgbbuf_();
    i = 7; pgsci_(&i);
    pgebuf_();

    /* ---- close ---- */
    pgslct_(&id);
    pgclos_();
    pqinf("STATE", 5);

    pgend_();

    /* ---- P4 text session on the requested device ---- */
    if (argc > 1) {
        float tx = 3.0f, ty = 6.0f;
        float ang = 45.0f, fj = 0.5f;
        int mm, pp, form, ncv;
        char numbuf[32];
        id = pgopen_(dev, (int)strlen(dev));
        printf("ps pgopen=%d\n", id);
        f1 = 0.0f; f2 = 10.0f; f3 = 0.0f; f4 = 10.0f;
        pgswin_(&f1, &f2, &f3, &f4);
        f1 = 0.1f; f2 = 0.9f; f3 = 0.1f; f4 = 0.9f;
        pgsvp_(&f1, &f2, &f3, &f4);
        f1 = 0.0f; f2 = 1.0f; f3 = 0.0f; f4 = 1.0f;
        pgsvp_(&f1, &f2, &f3, &f4);
        /* text with escapes, four fonts, several sizes */
        for (i = 1; i <= 4; i++) {
            pgscf_(&i);
            f1 = 3.0f; f2 = 1.5f * (float)i;
            pgptxt_(&f1, &f2, (const float[]){0.0f},
                    (const float[]){0.0f},
                    "Ord\\u2\\d10\\d\\gABg\\fn\\(2137)\\m25\\x\\.", 33);
        }
        i = 1; pgscf_(&i);
        /* justified, rotated text */
        tx = 5.0f; ty = 6.0f; ang = 45.0f; fj = 0.5f;
        pgptxt_(&tx, &ty, &ang, &fj, "rotated 45 fjust 0.5", 20);
        tx = 5.0f; ty = 7.0f; ang = 90.0f; fj = 1.0f;
        pgptxt_(&tx, &ty, &ang, &fj, "vertical", 8);
        /* text background color */
        i = 1; pgstbg_(&i);
        tx = 5.0f; ty = 5.0f;
        pgptxt_(&tx, &ty, (const float[]){0.0f}, (const float[]){0.0f},
                "with background", 15);
        i = -1; pgstbg_(&i);
        /* markers on the PS marker font path */
        for (i = 0; i <= 5; i++) {
            float mx = 1.0f + (float)i, my = 8.0f;
            int si = i;
            pgpt1_(&mx, &my, &si);
        }
        /* pgnumb round-trips drawn as text */
        {
            struct { int mm, pp, form; } cases[] = {
                {123, 2, 0}, {1234, 5, 1}, {456, -3, 0}, {78, -2, 1},
                {5, 3, 2}, {0, 0, 0}, {-42, 1, 0}, {98765, -4, 2}
            };
            for (i = 0; i < 8; i++) {
                mm = cases[i].mm; pp = cases[i].pp; form = cases[i].form;
                pgnumb_(&mm, &pp, &form, numbuf, &ncv, (int)sizeof(numbuf));
                if (ncv > (int)sizeof(numbuf))
                    ncv = (int)sizeof(numbuf);
                if (ncv < 1)
                    ncv = 1;
                {
                    float nx = 1.0f + (float)i;
                    pgptxt_(&nx, (const float[]){9.0f},
                            (const float[]){0.0f}, (const float[]){0.0f},
                            numbuf, ncv);
                }
            }
        }
        /* margin text: all sides */
        pgmtxt_("T", (const float[]){1.0f}, (const float[]){0.5f},
                (const float[]){0.0f}, "top", 1, 3);
        pgmtxt_("B", (const float[]){1.0f}, (const float[]){0.5f},
                (const float[]){0.0f}, "bottom", 1, 6);
        pgmtxt_("L", (const float[]){1.0f}, (const float[]){0.5f},
                (const float[]){0.0f}, "left", 1, 4);
        pgmtxt_("R", (const float[]){1.0f}, (const float[]){0.5f},
                (const float[]){0.0f}, "right", 1, 5);
        pgmtxt_("LV", (const float[]){1.0f}, (const float[]){0.5f},
                (const float[]){0.0f}, "lv", 2, 2);
        pgmtxt_("RV", (const float[]){1.0f}, (const float[]){0.5f},
                (const float[]){0.0f}, "rv", 2, 2);
        pglab_("x label", "y label", "top label", 7, 7, 10);
        pgclos_();
        pgend_();
    }
    (void)buf; (void)len;
    return 0;
}
