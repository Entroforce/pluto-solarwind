#ifndef SOLARWIND_AMR_TAGGING_H_
#define SOLARWIND_AMR_TAGGING_H_

/* Refinement criterion for PLUTO-Chombo (used by Src/Chombo/TagCells.cpp when
 * SOLARWIND_TAGGING is defined, see amr/build_amr.sh and amr/README.md).
 *
 * A zone gets the value grad[k][j][i] that is compared with Refine_thresh:
 *
 *  1. Shocks and compression fronts (CME-driven shock, stream interaction
 *     regions), as in Baratashvili et al. 2022 (Icarus, refinement where
 *     div(v) < 0):
 *         C = -div(v) * dr / |v|
 *     the relative velocity jump per radial zone; a discontinuity spread over
 *     ~2 zones gives C ~ dv / (2|v|) on every level. In the expanding ambient
 *     wind div(v) > 0, so C < 0 there.
 *  2. Heliospheric current sheet: zones where B_r changes sign with a
 *     theta or phi neighbour get SOLARWIND_TAG_HCS_VALUE (always refined),
 *     as the B_r sign-change criterion of Oran et al. 2013 (AWSoM).
 *
 * Physical-boundary ghost zones are not up to date when tagging, so the
 * radial / theta terms are skipped in the first and last zones.
 *
 * Optional region (as in Icarus: refine only around the Sun-Earth line and the
 * CME direction): zones outside SOLARWIND_TAG_PHI_MIN..MAX (grid longitude, deg;
 * Earth is at 180) or below SOLARWIND_TAG_RMIN (au) are never refined. Defaults:
 * the whole domain. With a spheromak CME the B_r sign-change test also marks the
 * flux rope itself (its B_r has both signs), i.e. it works as a CME tracer.
 */

#ifndef SOLARWIND_TAG_HCS
  #define SOLARWIND_TAG_HCS YES
#endif
#define SOLARWIND_TAG_HCS_VALUE 1.e10
#ifndef SOLARWIND_TAG_PHI_MIN
  #define SOLARWIND_TAG_PHI_MIN 0.0
#endif
#ifndef SOLARWIND_TAG_PHI_MAX
  #define SOLARWIND_TAG_PHI_MAX 360.0
#endif
#ifndef SOLARWIND_TAG_RMIN
  #define SOLARWIND_TAG_RMIN 0.0
#endif

static void solarwind_tag(double ***UU[], double ***grad, RBox *Gbox, double dx,
                          int ni, int nj)
{
  int i, j, k;
  const double dr  = dx;
  const double dth = dx * g_x2stretch;
  const double dph = dx * g_x3stretch;

  BOX_LOOP(Gbox, k, j, i) {
    const double r  = g_domBeg[IDIR] + (i + 0.5) * dr;
    const double th = g_domBeg[JDIR] + (j + 0.5) * dth;
    const double s  = sin(th);
    const double ph_deg = (g_domBeg[KDIR] + (k + 0.5) * dph) * 180.0 / CONST_PI;
    if (r < SOLARWIND_TAG_RMIN || ph_deg < SOLARWIND_TAG_PHI_MIN || ph_deg > SOLARWIND_TAG_PHI_MAX) {
      grad[k][j][i] = -1.0;
      continue;
    }

    #define VEL(dir, kk, jj, ii) (UU[MX1 + (dir)][kk][jj][ii] / UU[RHO][kk][jj][ii])

    const double vr = VEL(0, k, j, i), vt = VEL(1, k, j, i), vp = VEL(2, k, j, i);
    const double vabs = sqrt(vr * vr + vt * vt + vp * vp);

    double div = 0.0;
    if (i > 0 && i < ni - 1) {
      const double rp = r + dr, rm = r - dr;
      div += (rp * rp * VEL(0, k, j, i + 1) - rm * rm * VEL(0, k, j, i - 1)) / (2.0 * dr * r * r);
    }
    if (j > 0 && j < nj - 1) {
      div += (sin(th + dth) * VEL(1, k, j + 1, i) - sin(th - dth) * VEL(1, k, j - 1, i))
             / (2.0 * dth * r * s);
    }
    div += (VEL(2, k + 1, j, i) - VEL(2, k - 1, j, i)) / (2.0 * dph * r * s);
    #undef VEL

    double value = -div * dr / (vabs > 1.e-6 ? vabs : 1.e-6);

#if SOLARWIND_TAG_HCS == YES
    const double br = UU[BX1][k][j][i];
    int hcs = (br * UU[BX1][k + 1][j][i] < 0.0) || (br * UU[BX1][k - 1][j][i] < 0.0);
    if (j > 0)      hcs = hcs || (br * UU[BX1][k][j - 1][i] < 0.0);
    if (j < nj - 1) hcs = hcs || (br * UU[BX1][k][j + 1][i] < 0.0);
    if (hcs) value = SOLARWIND_TAG_HCS_VALUE;
#endif

    grad[k][j][i] = value;
  }
}

#endif
