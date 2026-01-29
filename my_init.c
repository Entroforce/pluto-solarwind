/* ///////////////////////////////////////////////////////////////////// */
/*! 
  \file  
  \brief Contains basic functions for problem initialization.

  The init.c file collects most of the user-supplied functions useful 
  for problem configuration.
  It is automatically searched for by the makefile.

  \author A. Mignone (mignone@ph.unito.it)
  \date   March 5, 2017
*/
/* ///////////////////////////////////////////////////////////////////// */
#include <netcdf.h>

#include "pluto.h"

int bc_read = -1;
int ibnd = -1;
int ibnd_next = -1;

typedef struct 
{
  double D [180 * 60 * 64]; // 64 is for the case when we have multiple frames in bnd.nc
  double V1[180 * 60 * 64]; // (up to 64, but still only the first frame is used)
  double T [180 * 60 * 64];
  double B1[180 * 60 * 64];
  double B3[180 * 60 * 64];
  double BP[180 * 60 * 64];
  double mean_D, mean_V, mean_T, mean_B1, mean_B3;
} BCData;


BCData BC, BCnext;

void readBndNc (int idx, BCData *data)
{
  char filename[100];
  int rc;
  int ncID;

  
  if (idx == 0)
    snprintf(filename, sizeof(filename), "bnd.nc");
  else
    snprintf(filename, sizeof(filename), "bnd-%d.nc", idx);
  
  printf("reading BC from %s\n", filename);
  
  rc = nc_open(filename, NC_NOWRITE, &ncID);
  if (rc != NC_NOERR)
  {
    printf("error opening BC file: %d\n", rc);
    exit(2);
  }
  
  int dimensionID, id;
  size_t n2, n3;
  
  nc_inq_dimid(ncID, "n2", &dimensionID);
  nc_inq_dimlen(ncID, dimensionID, &n2);
  
  nc_inq_dimid(ncID, "n3", &dimensionID);
  nc_inq_dimlen(ncID, dimensionID, &n3);
  
  nc_inq_varid(ncID, "D", &id);
  nc_get_var_double(ncID, id, data->D);
  nc_inq_varid(ncID, "V1", &id);
  nc_get_var_double(ncID, id, data->V1);
  nc_inq_varid(ncID, "T", &id);
  nc_get_var_double(ncID, id, data->T);
  nc_inq_varid(ncID, "B1", &id);
  nc_get_var_double(ncID, id, data->B1);
  nc_inq_varid(ncID, "B3", &id);
  nc_get_var_double(ncID, id, data->B3);
  nc_inq_varid(ncID, "BP", &id);
  nc_get_var_double(ncID, id, data->BP);
  
  
  int j, k;
  FILE *f;
  // f = fopen("/home/maksim/solarwind_hcs/bplog.txt", "w");
  // mean boundary values
  for (j = 0; j < 60; j++)
    for (k = 0; k < 180; k++)
    {
      int idx = 60 * k + j;
      // fprintf(f, "%d %d %lf\n", k, j, data->BP[idx]);
      data->mean_D  += data->D[idx];
      data->mean_V  += data->V1[idx];
      data->mean_T  += data->T[idx];
      data->mean_B1 += data->B1[idx];
      data->mean_B3 += data->B3[idx];
    }
  // fclose(f);
  
  data->mean_D /= (60 * 180);
  data->mean_V /= (60 * 180);
  data->mean_T /= (60 * 180);
  data->mean_B1 /= (60 * 180);
  data->mean_B3 /= (60 * 180);
}

void readBC ()
{
  if (g_inputParam[DAILYBC])
  {
    ibnd = -g_inputParam[DATESHIFT] - (int)g_time; // 10 at g_time = 0, 0 at g_time = 10
    
    if (bc_read != ibnd)
    {
      readBndNc(ibnd, &BC);
      if (ibnd > 0)
        readBndNc(ibnd - 1, &BCnext);
      bc_read = ibnd;
    }
  }
  else
  {
    ibnd = 0;
    if (bc_read != 0)
    {
      readBndNc(0, &BC);
      bc_read = 0;
    }
  }
}

/* ********************************************************************* */
void Init (double *v, double x1, double x2, double x3)
/*! 
 * The Init() function can be used to assign initial conditions as
 * as a function of spatial position.
 *
 * \param [out] v   a pointer to a vector of primitive variables
 * \param [in] x1   coordinate point in the 1st dimension
 * \param [in] x2   coordinate point in the 2nd dimension
 * \param [in] x3   coordinate point in the 3rd dimension
 *
 * The meaning of x1, x2 and x3 depends on the geometry:
 * \f[ \begin{array}{cccl}
 *    x_1  & x_2    & x_3  & \mathrm{Geometry}    \\ \noalign{\medskip}
 *     \hline
 *    x    &   y    &  z   & \mathrm{Cartesian}   \\ \noalign{\medskip}
 *    R    &   z    &  -   & \mathrm{cylindrical} \\ \noalign{\medskip}
 *    R    & \phi   &  z   & \mathrm{polar}       \\ \noalign{\medskip}
 *    r    & \theta & \phi & \mathrm{spherical} 
 *    \end{array}
 *  \f]
 *
 * Variable names are accessed by means of an index v[nv], where
 * nv = RHO is density, nv = PRS is pressure, nv = (VX1, VX2, VX3) are
 * the three components of velocity, and so forth.
 *
 *********************************************************************** */
{
  readBC();
  
  double coef1 = 0.1 / (x1);
  double coef2 = 0.1 * 0.1 / (x1 * x1);
  double coef3 = 0.1 * 0.1 * 0.1 / (x1 * x1 * x1);

  v[RHO] = BC.mean_D / CONST_mp / 1000.0 * coef2;
  v[VX1] = BC.mean_V / 1000.0 / 149597870.7 * 86400;
  v[VX2] = 0;
  v[VX3] = 0;

  double mu = MeanMolecularWeight(v);
  #if HAVE_ENERGY
  v[PRS] = v[RHO] * (BC.mean_T * coef1) / (KELVIN * mu);
  #endif

  #if PHYSICS == MHD || PHYSICS == RMHD
  v[BX1] = BC.mean_B1 * coef3;
  v[BX2] = 0.0;
  v[BX3] = BC.mean_B3 * coef3;

  v[AX1] = 0.0;
  v[AX2] = 0.0;
  v[AX3] = 0.0;
  v[TRC] = 0.0;
  #endif

  g_OmegaZ = +2.0 * CONST_PI / 365.25;
  g_gamma = 1.5;
}

/* ********************************************************************* */
void InitDomain (Data *d, Grid *grid)
/*! 
 * Assign initial condition by looping over the computational domain.
 * Called after the usual Init() function to assign initial conditions
 * on primitive variables.
 * Value assigned here will overwrite those prescribed during Init().
 *
 *
 *********************************************************************** */
{
}

/* ********************************************************************* */
void Analysis (const Data *d, Grid *grid)
/*! 
 *  Perform runtime data analysis.
 *
 * \param [in] d the PLUTO Data structure
 * \param [in] grid   pointer to array of Grid structures  
 *
 *********************************************************************** */
{

}
#if PHYSICS == MHD
/* ********************************************************************* */
void BackgroundField (double x1, double x2, double x3, double *B0)
/*!
 * Define the component of a static, curl-free background 
 * magnetic field.
 *
 * \param [in] x1  position in the 1st coordinate direction \f$x_1\f$
 * \param [in] x2  position in the 2nd coordinate direction \f$x_2\f$
 * \param [in] x3  position in the 3rd coordinate direction \f$x_3\f$
 * \param [out] B0 array containing the vector componens of the background
 *                 magnetic field
 *********************************************************************** */
{
   B0[0] = 0.0;
   B0[1] = 0.0;
   B0[2] = 0.0;
}
#endif

void InterpolateBC (BCData *data, RBox *box, double t, int j, int k,
                    double *D, double *V1, double *T, double *B1, double *B3, double *BP, double x1)
{ 
  // FILE *f = fopen("proc.txt", "a");

  double jj = j;// - 2;
  double kk = k;// - 2 + (prank * ((abs(box->kend - box->kbeg) + 1) - 4));
  // fprintf("Proc %d: %lf %lf -> %lf %lf\n", prank, j, k, jj, kk);
  // fclose(f);
  
  if (jj < 0)
    jj = 0;
  if (jj > 59)
    jj = 59;
        
  while (kk < 0)
    kk += 180;
  while (kk > 179)
    kk -= 180;
        
  //kk -= (180 * g_time / 27.2753);
  
  // Carrington sidereal rotation rate
  kk -= (180 * t / 25.38);
  // Take into account frame rotation and get synodic rotation rate (27.2753)
  kk += (t * 180 * g_OmegaZ / (2 * CONST_PI));
  
  while (kk < 0)
    kk += 180;
  while (kk >= 180)
    kk -= 180;
  
  int kk0 = (int)kk;
  int kk1 = kk0 + 1;
  
  while (kk1 > 179)
    kk1 -= 180;
  
  int idx0 = 60 * kk0 + jj;
  int idx1 = 60 * kk1 + jj;
  double s = kk - kk0;

  *D = data->D[idx0] * (1 - s) + data->D[idx1] * s;
  *V1 = data->V1[idx0] * (1 - s) + data->V1[idx1] * s;
  *T = data->T[idx0] * (1 - s) + data->T[idx1] * s;
  *B1 = data->B1[idx0] * (1 - s) + data->B1[idx1] * s;
  *B3 = data->B3[idx0] * (1 - s) + data->B3[idx1] * s;
  // FILE *f = fopen("/home/maksim/solarwind_hcs/bp2log.txt", "a");
  // fprintf(f, "%d %lf\n", idx0, data->BP[idx0]);
  // fclose(f);
  *BP = data->BP[idx0] * (1 - s) + data->BP[idx1] * s;

  // OK, we calculated parameters at x1 = 0.1 AU, now need to extrapolate
  // to smaller distance for the ghost cell
  double coef1 = 0.1 / (x1);
  double coef2 = 0.1 * 0.1 / (x1 * x1);
  double coef3 = 0.1 * 0.1 * 0.1 / (x1 * x1 * x1);

  *D *= coef2;
  *T *= coef1;
  *B1 *= coef3;
  *B3 *= coef3;
}


/* ********************************************************************* */
void UserDefBoundary (const Data *d, RBox *box, int side, Grid *grid) 
/*! 
 *  Assign user-defined boundary conditions.
 *
 * \param [in,out] d  pointer to the PLUTO data structure containing
 *                    cell-centered primitive quantities (d->Vc) and 
 *                    staggered magnetic fields (d->Vs, when used) to 
 *                    be filled.
 * \param [in] box    pointer to a RBox structure containing the lower
 *                    and upper indices of the ghost zone-centers/nodes
 *                    or edges at which data values should be assigned.
 * \param [in] side   specifies the boundary side where ghost zones need
 *                    to be filled. It can assume the following 
 *                    pre-definite values: X1_BEG, X1_END,
 *                                         X2_BEG, X2_END, 
 *                                         X3_BEG, X3_END.
 *                    The special value side == 0 is used to control
 *                    a region inside the computational domain.
 * \param [in] grid  pointer to an array of Grid structures.
 *
 *********************************************************************** */
{
  int   i, j, k, nv;
  double  *x1, *x2, *x3;

  readBC();
  
  x1 = grid->x[IDIR];
  x2 = grid->x[JDIR];
  x3 = grid->x[KDIR];

  double t = g_time + g_inputParam[DATESHIFT] + ibnd;
  
  if (side == 0) {    /* -- check solution inside domain -- */
    DOM_LOOP(k,j,i){}
  }

  if (side == X1_BEG){  /* -- X1_BEG boundary -- */
    if (box->vpos == CENTER) {
      char buffer[10];
      sprintf(buffer, "proc%2d.txt", prank);
      // FILE *f = fopen(buffer, "a");
      int size_y = grid->np_int_glob[1] / NX2; // j
      int size_x = grid->np_int_glob[2] / NX3; // k

      int cur_proc_y = prank / size_y;
      int cur_proc_x = prank % size_x;

      // fprintf(f, "PROC per J %d PROC per K %d\n");
      // fprintf(f, "j from %d, k from %d", NX2 * cur_proc_y, NX3 * cur_proc_x);
      
      BOX_LOOP(box,k,j,i){

        double D, V1, T, B1, B3, BP;
        
        // printf("PROC %d\n", g_nprocs);
        // fprintf(f, "GRID %d %d\n", grid->np_int_glob[1], grid->np_int_glob[2]);
        // fprintf(f, "BOX %d %d %d\n", box->iend, box->jend, box->kend);
        // split global grid for processor domains (2d grid on radial slice)
        // each processor work in separate domain  

        int jj = NX2 * cur_proc_y + j - 2;
        int kk = NX3 * cur_proc_x + k - 2;

        InterpolateBC(&BC, box, t, jj, kk, &D, &V1, &T, &B1, &B3, &BP, x1[i]);
#ifdef NTRACER
        d->Vc[TRC][k][j][i] = BP * 100.0;
        // if (fabs(BP) < 0.99)
        //   d->Vc[TRC][k][j][i] = 100;    // HCS
        // else if (BP > 0.95)
        //   d->Vc[TRC][k][j][i] = 0; // positive field
        // else if (BP < -0.95)
        //  d->Vc[TRC][k][j][i] = -100; // negative field
        // fprintf(f, "%d %d %lf %lf\n", k, j, BP, d->Vc[TRC][k][j][i]);
#endif

        if (ibnd > 0)
        {
          double Dnext, V1next, Tnext, B1next, B3next, dummy;
          InterpolateBC(&BCnext, box, t - 1, j, k, &Dnext, &V1next, &Tnext, &B1next, &B3next, &dummy, x1[i]);
          double q = t - floor(t);

          D  = D  * (1 - q) + Dnext  * q;
          V1 = V1 * (1 - q) + V1next * q;
          T  = T  * (1 - q) + Tnext  * q;
          B1 = B1 * (1 - q) + B1next * q;
          B3 = B3 * (1 - q) + B3next * q;
        }

        d->Vc[RHO][k][j][i] = D / CONST_mp / 1000.0;
        double v = V1 / 1000.0;  // km/s
        d->Vc[VX1][k][j][i] = v / 149597870.7 * 86400; // au/day
        d->Vc[VX2][k][j][i] = 0.;
        // take into account frame rotation
        // (the velocity is radial in the inertial frame but not in rotating frame)
        d->Vc[VX3][k][j][i] = -g_OmegaZ * x1[i] * sin(x2[j]);
#if HAVE_ENERGY
        double mu = MeanMolecularWeight(NULL);
        d->Vc[PRS][k][j][i] = d->Vc[RHO][k][j][i] * T /(KELVIN*mu);
#endif

        // As per documentation: units must be [Gauss / sqrt(4 pi density velocity^2)]
        // In the bnd.nc, units are teslas, 1 T = 1e4 G
        // see also init.c in Whistler_Waves
        d->Vc[BX1][k][j][i] = B1 * 1e4 /sqrt(4.0*CONST_PI*UNIT_DENSITY)/UNIT_VELOCITY;
        d->Vc[BX2][k][j][i] = 0.;
        d->Vc[BX3][k][j][i] = B3 * 1e4 /sqrt(4.0*CONST_PI*UNIT_DENSITY)/UNIT_VELOCITY;
      }
      // if (side == X1_BEG && box->vpos == CENTER){
      //   int i = IBEG;
      //   for (k = box->kbeg; k <= box->kend; k++){
      //    for (j = box->jbeg; j <= box->jend; j++){
      //      d->Vc[TRC][k][j][i] = BP;
      //    }
      //   }
      // }
      // fclose(f);
    }
  }
}

#if BODY_FORCE != NO
/* ********************************************************************* */
void BodyForceVector(double *v, double *g, double x1, double x2, double x3)
/*!
 * Prescribe the acceleration vector as a function of the coordinates
 * and the vector of primitive variables *v.
 *
 * \param [in] v  pointer to a cell-centered vector of primitive 
 *                variables
 * \param [out] g acceleration vector
 * \param [in] x1  position in the 1st coordinate direction \f$x_1\f$
 * \param [in] x2  position in the 2nd coordinate direction \f$x_2\f$
 * \param [in] x3  position in the 3rd coordinate direction \f$x_3\f$
 *
 *********************************************************************** */
{
  double g0 = (UNIT_LENGTH / (UNIT_VELOCITY * UNIT_VELOCITY));
  double r2 = x1 * x1 * UNIT_LENGTH * UNIT_LENGTH;
  
  g[IDIR] = -(CONST_G * CONST_Msun / r2) * g0;
}

#endif
