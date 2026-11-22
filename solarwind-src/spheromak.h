#ifndef SOLARWIND_SPHEROMAK_H_
#define SOLARWIND_SPHEROMAK_H_

/* Linear force-free spheromak CME inserted through the inner boundary
   (Chandrasekhar-Kendall; as in EUHFORIA, Verbeke et al. 2019, Scolini et al. 2019).

   Enabled when the run directory has spheromak.ini ("key value" lines, # comments):
     t0        h      time the front reaches the inner boundary, from obsdate of bnd.nc
     lat, lon  deg    direction of propagation, HEEQ (lon > 0 to the west of Earth)
     v         km/s   translation (radial) speed of the sphere
     radius    au     sphere radius (or halfwidth in deg: radius = r_b sin(halfwidth))
     rho       kg/m3  uniform density inside        (default 1e-18)
     T         K      uniform temperature inside    (default 8e5)
     flux      Wb     toroidal magnetic flux        (default 5e13)
     tilt      deg    flux-rope axis at the front, from the solar equator
                      (0: east-west, 90: south-north)
     helicity  +1/-1  right/left handed
   While enabled the CME frames of bnd.nc are ignored (ambient wind only).

   The sphere front touches r_b = 0.1 au at t0, the centre moves radially with v, and the
   boundary cells inside the sphere get the spheromak field, velocity v along the
   propagation direction, rho and T, until the whole sphere has passed (2 radius / v). */

#include <stdio.h>
#include <string.h>
#include <math.h>

#define SPH_X1 4.493409457909064   /* first zero of j1 */

typedef struct {
    int on;
    double t0, lat, lon, v, radius, rho, T, flux, tilt, helicity;
    double B0;           /* T */
    double v_au;         /* au/day */
    double c[3], z[3];   /* propagation direction, symmetry axis (grid Cartesian) */
} spheromak_t;

spheromak_t g_sph = {0};

static double sph_j1(double x) { return sin(x) / (x * x) - cos(x) / x; }

static void sph_cross(const double *a, const double *b, double *o) {
    o[0] = a[1] * b[2] - a[2] * b[1];
    o[1] = a[2] * b[0] - a[0] * b[2];
    o[2] = a[0] * b[1] - a[1] * b[0];
}

static double sph_dot(const double *a, const double *b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }

void spheromak_read(const char *path) {
    FILE *f = fopen(path, "r");
    if (!f) return;
    double halfwidth = -1;
    g_sph.rho = 1e-18; g_sph.T = 8e5; g_sph.flux = 5e13; g_sph.helicity = 1; g_sph.radius = -1;
    char line[256], key[64];
    double val;
    while (fgets(line, sizeof line, f)) {
        if (line[0] == '#' || sscanf(line, "%63s %lf", key, &val) != 2) continue;
        if      (!strcmp(key, "t0"))        g_sph.t0 = val;
        else if (!strcmp(key, "lat"))       g_sph.lat = val;
        else if (!strcmp(key, "lon"))       g_sph.lon = val;
        else if (!strcmp(key, "v"))         g_sph.v = val;
        else if (!strcmp(key, "radius"))    g_sph.radius = val;
        else if (!strcmp(key, "halfwidth")) halfwidth = val;
        else if (!strcmp(key, "rho"))       g_sph.rho = val;
        else if (!strcmp(key, "T"))         g_sph.T = val;
        else if (!strcmp(key, "flux"))      g_sph.flux = val;
        else if (!strcmp(key, "tilt"))      g_sph.tilt = val;
        else if (!strcmp(key, "helicity"))  g_sph.helicity = val >= 0 ? 1 : -1;
    }
    fclose(f);
    if (g_sph.radius <= 0 && halfwidth > 0) g_sph.radius = 0.1 * sin(halfwidth * CONST_PI / 180.0);
    if (g_sph.radius <= 0 || g_sph.radius >= 0.1 || g_sph.v <= 0 || g_sph.rho <= 0 || g_sph.T <= 0) {
        printLog("! spheromak.ini: need v > 0, radius (0 < radius < 0.1 au) or halfwidth, rho > 0, T > 0\n");
        QUIT_PLUTO(1);
    }

    /* toroidal flux = 2 B0 r0^2 I / x1^2, I = int_0^x1 x j1(x) dx (Simpson) */
    int n = 2000;
    double h = SPH_X1 / n, I = 0;
    for (int i = 0; i <= n; ++i) {
        double x = i * h, fx = (x < 1e-8) ? 0 : x * sph_j1(x);
        I += fx * ((i == 0 || i == n) ? 1 : (i % 2 ? 4 : 2));
    }
    I *= h / 3;
    double r0 = g_sph.radius * 1.495978707e11;
    g_sph.B0 = g_sph.flux * SPH_X1 * SPH_X1 / (2 * r0 * r0 * I);
    g_sph.v_au = g_sph.v / 149597870.7 * 86400;

    /* grid: x3 = HEEQ longitude + pi, x2 = colatitude */
    double th = CONST_PI / 2 - g_sph.lat * CONST_PI / 180, ph = g_sph.lon * CONST_PI / 180 + CONST_PI;
    double er[3] = {sin(th) * cos(ph), sin(th) * sin(ph), cos(th)};
    double et[3] = {cos(th) * cos(ph), cos(th) * sin(ph), -sin(th)};
    double ep[3] = {-sin(ph), cos(ph), 0};
    double tl = g_sph.tilt * CONST_PI / 180, a[3];
    for (int i = 0; i < 3; ++i) {
        a[i] = cos(tl) * ep[i] - sin(tl) * et[i];   /* axis direction at the front */
        g_sph.c[i] = er[i];
    }
    sph_cross(er, a, g_sph.z);   /* (c x a) x c = a: toroidal direction at the front is a */
    g_sph.on = 1;
    printLog("[SPHEROMAK] t0 %g h, lat %g, lon %g, v %g km/s, radius %g au, rho %g, T %g, flux %g Wb, "
             "tilt %g, H %g, B0 %g nT, I %g, insertion %g h\n",
             g_sph.t0, g_sph.lat, g_sph.lon, g_sph.v, g_sph.radius, g_sph.rho, g_sph.T, g_sph.flux,
             g_sph.tilt, g_sph.helicity, g_sph.B0 * 1e9, I, 2 * g_sph.radius / g_sph.v_au * 24);
}

/* t: days from obsdate. Returns 1 inside the sphere: rho [kg/m3], T [K],
   v and B in grid spherical components (km/s, T). */
int spheromak_state(double r, double th, double ph, double t,
                    double *rho, double *T, double *v, double *B) {
    if (!g_sph.on) return 0;
    double dt = t - g_sph.t0 / 24.0;
    double rs = g_sph.radius;
    if (dt < 0 || dt > 2 * rs / g_sph.v_au) return 0;
    double rc = 0.1 - rs + g_sph.v_au * dt;
    double P[3] = {r * sin(th) * cos(ph), r * sin(th) * sin(ph), r * cos(th)};
    double d[3];
    for (int i = 0; i < 3; ++i) d[i] = P[i] - rc * g_sph.c[i];
    double rr = sqrt(sph_dot(d, d));
    if (rr >= rs) return 0;

    double x = SPH_X1 * rr / rs, j1x, dj1;
    if (x < 1e-4) { j1x = 1.0 / 3; dj1 = 1.0 / 3; }
    else {
        double j1 = sph_j1(x);
        j1x = j1 / x;
        dj1 = sin(x) / x - 2 * j1 / x;   /* j1'(x) = j0 - 2 j1 / x */
    }
    double Bv[3] = {0, 0, 0};
    double B0 = g_sph.B0;
    if (rr < 1e-12) {
        for (int i = 0; i < 3; ++i) Bv[i] = 2 * B0 / 3 * g_sph.z[i];
    } else {
        double er[3] = {d[0] / rr, d[1] / rr, d[2] / rr};
        double ct = sph_dot(er, g_sph.z), st = sqrt(fmax(0.0, 1 - ct * ct));
        double Br = 2 * B0 * j1x * ct;
        for (int i = 0; i < 3; ++i) Bv[i] = Br * er[i];
        if (st > 1e-10) {
            double ep[3], et[3];
            sph_cross(g_sph.z, er, ep);
            for (int i = 0; i < 3; ++i) ep[i] /= st;
            sph_cross(ep, er, et);
            double Bt = -B0 * (j1x + dj1) * st;
            double Bp = g_sph.helicity * B0 * x * j1x * st;
            for (int i = 0; i < 3; ++i) Bv[i] += Bt * et[i] + Bp * ep[i];
        }
    }
    double gr[3] = {sin(th) * cos(ph), sin(th) * sin(ph), cos(th)};
    double gt[3] = {cos(th) * cos(ph), cos(th) * sin(ph), -sin(th)};
    double gp[3] = {-sin(ph), cos(ph), 0};
    B[0] = sph_dot(Bv, gr); B[1] = sph_dot(Bv, gt); B[2] = sph_dot(Bv, gp);
    v[0] = g_sph.v * sph_dot(g_sph.c, gr);
    v[1] = g_sph.v * sph_dot(g_sph.c, gt);
    v[2] = g_sph.v * sph_dot(g_sph.c, gp);
    *rho = g_sph.rho;
    *T = g_sph.T;
    return 1;
}

#endif
