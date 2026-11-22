#ifndef SOLARWIND_UTILS_H_
#define SOLARWIND_UTILS_H_

#include "pluto.h"

double convert_to_pluto_time(double time) {
    return time / 86400.0;
}

int get_data_index(int frame, int k, int j) {
  return (frame * 180 + k) * 60 + j;
}

int min(int x, int y) {
    return x < y ? x : y;
}

int max(int x, int y) {
    return x < y ? y : x;
}

int obsdate_cal_to_seconds_from_midnight(const char* date) {
    char hour[3] = {date[11], date[12], '\0'};
    return atoi(hour) * 60 * 60;
}

void map_to_global_indexes(const Grid* grid, const int local_j, const int local_k,
                           double* global_j, double* global_k) {
#ifdef CH_SPACEDIM
    /* AMR (Chombo): patches have arbitrary placement and refinement level,
       so get the bnd.nc cell from the cell-center coordinates.
       bnd.nc covers theta in [pi/6, 5pi/6] with 60 cells and phi in [0, 2pi) with 180. */
    const double theta_beg = CONST_PI / 6.0, theta_end = 5.0 * CONST_PI / 6.0;
    const double x2 = grid->x[JDIR][local_j];
    const double x3 = grid->x[KDIR][local_k];
    *global_j = floor((x2 - theta_beg) / (theta_end - theta_beg) * 60.0);
    *global_k = floor(x3 / (2.0 * CONST_PI) * 180.0);
#else
    int total_pieces_k = 180 / NX3;
    *global_j = local_j - 2 + prank / total_pieces_k * NX2;
    *global_k = local_k - 2 + prank % total_pieces_k * NX3;
#endif
    if (*global_j < 0)      *global_j = 0;
    if (*global_j > 59)     *global_j = 59;
    while (*global_k < 0)   *global_k += 180;
    while (*global_k > 179) *global_k -= 180;
}

#endif
