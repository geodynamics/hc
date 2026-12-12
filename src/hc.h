/*

  header file for Hager & O'Connell experimental code

  Thorsten (thwbecker@post.harvard.edu)


*/
#ifndef __HC_READ_HEADER_FILE__
#include "hc_filenames.h"
#include <math.h>



/*

  general variable type defines

*/
#ifndef hc_boolean
#define hc_boolean unsigned short
#endif

/*

  precision of the main floating point type HC_PREC, selected at
  compile time with -DHC_PRECISION=16 (double, the default) or
  -DHC_PRECISION=8 (float). HC_HIGH_PREC is double in both cases. The
  prototypes for both are generated with cproto, see hc_auto_proto.h.
  The long double variant (32) was removed in 11/2026, since it
  computed the propagators in double anyway (pow, exp, log without
  tgmath)

*/
#ifndef HC_PRECISION
#define HC_PRECISION 16
#endif
#if (HC_PRECISION != 16) && (HC_PRECISION != 8)
#error "HC_PRECISION: 16 (double) or 8 (float)"
#endif

#ifndef __HC_PREC_DEFINED__

#if HC_PRECISION == 16		/* double precision */
#define HC_PREC double
#define HC_FLT_FORMAT "%lf"
#define HC_TWO_FLT_FORMAT "%lf %lf"
#define HC_THREE_FLT_FORMAT "%lf %lf %lf"
#define HC_EPS_PREC 3e-16
#else				/* single precision */
#define HC_PREC float
#define HC_FLT_FORMAT "%f"
#define HC_TWO_FLT_FORMAT "%f %f"
#define HC_THREE_FLT_FORMAT "%f %f %f"
#define HC_EPS_PREC 3e-7
#endif
#define HC_HIGH_PREC double	/* for some computations, in both cases */

#define HC_BIN_PREC float	/* precision for binary I/O */

#ifndef HC_CPREC
#define HC_CPREC HC_PREC
#endif
#define __HC_PREC_DEFINED__

#endif

#ifndef GGRD_CHAR_LENGTH
#define HC_CHAR_LENGTH 1000		/* length of char arrays */
#else
#define HC_CHAR_LENGTH GGRD_CHAR_LENGTH
#endif



#ifndef __HC_DEF_COMPLEX__
/* complex variables */
struct hc_scmplx{			/* single precision */
  float dr,di;
};
struct hc_dcmplx{			/* double precision */
  double dr,di;
};
#define __HC_DEF_COMPLEX__
#endif

/*

  mathematical constants and angle conversions for all parts of hc
  (solver, spherical harmonics in sh/, plates/, ggrd/), defined only
  here; the values are given to more digits than double precision
  resolves. Earth model and other physical constants are in
  hc_constants.h

*/
#ifndef M_PI
#define M_PI 3.1415926535897932384626433832795
#endif
#define HC_PI M_PI						/* pi */
#define HC_TWOPI 6.2831853071795864769252867665590		/* 2 pi */
#define HC_PIHALF 1.5707963267948966192313216916398		/* pi/2 */
#define HC_TWO_SQRT_PI 3.5449077018110320545963349666823	/* sqrt(4 pi) */
#ifndef SQRT_TWO						/* sqrt(2) */
#ifdef M_SQRT2
#define SQRT_TWO M_SQRT2
#else
#define SQRT_TWO  1.41421356237309504880168872420970
#endif
#endif
#ifndef PIOVERONEEIGHTY						/* pi/180 */
#define PIOVERONEEIGHTY  0.017453292519943295769236907684886
#endif
#ifndef ONEEIGHTYOVERPI						/* 180/pi */
#define ONEEIGHTYOVERPI  57.295779513082320876798154814105
#endif
#ifndef DEG2RAD
#define DEG2RAD(x) ((x) * PIOVERONEEIGHTY)
#endif
#ifndef RAD2DEG
#define RAD2DEG(x) ((x) * ONEEIGHTYOVERPI)
#endif


#define HC_SCALAR 0
#define HC_VECTOR 1

/* storage location of A(i,j) in a LAPACK style band matrix, see hc_matrix.c */
#define HC_BAND_INDEX(i,j,kl,ku,ldab) (((kl)+(ku)+(i)-(j)) + (j)*(ldab))

/*

  PREM

*/
#include "prem.h"

/*

  Other Earth model, and modeling constants

*/
#include "hc_constants.h"


/*

  spherical harmonics

*/
#include "sh.h"


#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
/* do we need this for 64 bit? OS-X didn't like it */
//#include <malloc.h>

#include <limits.h>


/*

  use short format for spherical harmonic models

*/
#define HC_DEFAULT_INTERNAL_FORMAT SH_RICK /* by default, use Rick's
					      spherical harmonic
					      routines internally  */


/*

  for H & C solutions

*/
struct hc_sm{
  HC_HIGH_PREC u[6][4];		/* propagated solutions, in the higher
				   precision since they are combined
				   with cancellation of large terms */
};
/*
  for polsol and solve
*/
struct hc_ps{
  /* scaling factors will only be computed once */
  int ncalled;
  HC_HIGH_PREC rho_scale;
  HC_HIGH_PREC alpha, beta, geoid_factor;
  hc_boolean rho_init,
    prop_params_init, 	/* parameters for propagator computation */
    abg_init  ,		/* alpha, beta factors */
    prop_mats_init;	/* will be true only if save_prop_mats is
			   requested  */
  int solver_kludge_l;		/* for treating higher orders
				   differently  */

  /* for solve */
  hc_boolean tor_init, pol_init;
};
/*
  poloidal solver methods, see hc_polsol.c and hc_polsol_ms.c
*/
/* kernel types, see hc_kernel.c */
#define HC_NKERNEL 3		/* number of kernel types */
#define HC_KERNEL_GEOID 0	/* geoid */
#define HC_KERNEL_RTRAC_SURF 1	/* radial traction at the surface */
#define HC_KERNEL_RTRAC_CMB 2	/* radial traction at the CMB */
#define HC_POLSOL_PROPAGATOR 0	/* classic propagator matrix method */
#define HC_POLSOL_MS 1		/* multiple shooting, see hc_polsol_ms.c */
#define HC_POLSOL_DEFAULT HC_POLSOL_MS /* multiple shooting is the
					  default since 11/2026, before,
					  the propagator method was the only
					  option */
#define HC_MS_MAX_GROWTH_DEFAULT 1e4 /* max (r2/r1)^(2l+3) per interval */
/*
  level structure and work space for the multiple shooting solver
*/
struct hc_ms{
  hc_boolean init;
  int lmax;			/* lmax the levels were refined for */
  HC_PREC max_growth;		/* refinement criterion */
  int n,nalloc;			/* number of refined levels */
  int nout;			/* number of output layers */
  HC_PREC *r,*visc,*rho,*den;	/* level radii, interval viscosities,
				   level densities and density source
				   factors */
  int *isrc,*ipb,*iout;		/* source, phase boundary and output
				   indices per level, -1 if none */
  int nsys,ldab,lfact,ncmb;	/* system size, band leading
				   dimension, l of current
				   factorization, number of CMB rows */
  HC_HIGH_PREC *ab,*rhs,*prop,*ppot; /* band matrix, right hand side,
					propagators */
  int *ipiv;
};
/*

  plate motions from the torque balance on rigid plates, see hc_plates.c

*/
#define HC_PLATE_CODE_LEN 8	/* maximum length of plate codes */
#define HC_PLATE_ZTRAC_DEFAULT 100.0 /* depth of the traction evaluation [km] */
#define HC_PLATE_DX_DEFAULT 0.5	/* output grid spacing [deg] */
#define HC_PLATE_LMAX_GRID_DEFAULT 511 /* integration grid resolution */
#define HC_PLATE_SVD_TOL 1.0e-8	/* relative singular value cutoff */

#define HC_PLATE_ARC_NV 11	/* doubles per great circle sub-arc */

struct hc_pseg{			/* input boundary segment or outline */
  char a[HC_PLATE_CODE_LEN+1];	/* plate code(s), b empty for a closed */
  char b[HC_PLATE_CODE_LEN+1];	/* outline of plate a */
  int n;			/* number of points */
  double *lon,*lat;		/* points [deg] */
  int n0,n1;			/* end point nodes */
};

struct hc_plate_ring{		/* closed outline of a plate */
  int nv;			/* number of vertices, closed (last = first) */
  double *v;			/* unit vectors [3*nv] */
  int narc;			/* number of great circle sub-arcs that are
				   monotone in z, canonical direction */
  double *arc;			/* HC_PLATE_ARC_NV values per sub-arc */
  int nmer;			/* number of crossings with the
				   reference half meridian */
  double *zmer;			/* their z, sorted ascending */
  double zmin,zmax;		/* z range */
  int nseg;			/* segments used (segment input) */
  int *seg,*dir;		/* and their direction (+1/-1) */
  int orient;			/* +1/-1: orientation with the plate on
				   the left */
};

struct hc_plate_fit{		/* fit of predicted to observed plate
				   motions, see hc_plates_fit */
  int nobs;			/* number of plates compared */
  double r,rw,vr,vrw;		/* Euler vectors: correlation and
				   variance reduction, unweighted and
				   plate area weighted (Becker &
				   O'Connell 2001) */
  double rv,vrv;		/* the same for the velocity fields */
  double vrms_mod,vrms_obs;	/* rms velocities [cm/yr] */
};

struct hc_plates{
  int np;			/* number of plates */
  char (*code)[HC_PLATE_CODE_LEN+1]; /* plate codes */
  int nring;			/* number of rings */
  struct hc_plate_ring *ring;	/* rings */
  int *ring_plate;		/* plate index of each ring */
  double *area;			/* plate areas from the outlines [sr] */
  int *ref_in;			/* plate contains the reference point? */
  double lonref;		/* longitude of the reference half
				   meridian [deg] */
  double zref;			/* z of the reference point on it */
  double *adj;			/* length of the common boundary of
				   plates i and j [deg], np x np, NULL
				   for closed outline input */
  /* Gauss grid for the analysis of plate velocities and the
     integration of torques */
  int lmax_grid;		/* resolution of that grid */
  struct sh_lms *gexp;		/* expansions that define that grid
				   (points, weights) */
  int ng;			/* number of points */
  int *gid;			/* plate index of each point */
  double *gx;			/* unit position vectors [3*ng] */
  double *gw;			/* integration weights [ng], sum 4 pi */
  /* regular grid for output */
  double dx;			/* spacing [deg] */
  int nrlat,nrlon;
  int *rid;			/* plate index of each point */
  /* solution parameters */
  int lmax;			/* maximum degree of the flow solutions */
  double ztrac;			/* depth of the tractions [km] */
  double rtrac;			/* corresponding radius, non-dim */
  /* results */
  double *qmat;			/* integral of (I - r r^T) over each
				   plate [9*np] */
  double *tdrive;		/* driving torques [3*np], N m */
  double *pmat;			/* interaction matrix [3np x 3np], N m
				   per deg/Myr, column major */
  double *omega;		/* Euler vectors [3*np], deg/Myr */
  double *sval;			/* singular values of pmat [3np] */
  int nsval_used;		/* number of singular values used */
  hc_boolean have_obs;		/* observed Euler vectors available? */
  double *omega_obs;		/* observed Euler vectors [3*np],
				   deg/Myr */
  int *obs_mask;		/* plate has an observed Euler vector?
				   [np] */
  hc_boolean obs_nnr;		/* net rotation of the observed vectors
				   removed over this geometry? */
  double obs_netrot[3];		/* the net rotation that was removed */
  char obs_source[HC_CHAR_LENGTH+1]; /* where they came from */
  double fit_amin;		/* plates smaller than this [sr] are not
				   used in the fit measures */
  double *lpos;			/* a grid point inside each plate near
				   its centroid, unit vectors [3*np] */
  struct sh_lms *upvel;		/* pol/tor expansions of the unit
				   rotations, internal convention
				   [2*3*np] */
  int ncoef;			/* coefficients per expansion (A,B for
				   all l,m up to lmax, l = 0 included) */
  double *ucoef;		/* the same, with the normalization of
				   the vector harmonics (int |Y|^2 = 4
				   pi), [3*np][pol,tor][ncoef] */
};

/*


  parameter structure to allow for settings that are specific to the
  implementation and higher level than the calls to the subroutines


*/
struct hc_parameters{
  hc_boolean compressible;	/* compressibility following Panasyuk
				   et al. (1996), as implemented by
				   Steinberger (2000) */
  hc_boolean free_slip;		/* surface mechanical boundary condition */
  hc_boolean no_slip;		/*
				  zero surface velocities
				*/
  hc_boolean platebc;		/* plate velocity BC */
  HC_PREC dens_anom_scale;	/* default density anomaly scaling to
				   go from PREM percent traveltime
				   anomalies to density anomalies */
  hc_boolean scale_dens_anom_with_prem; /* scale input anomalies with
					   PREM, or average mantle
					   density */
  hc_boolean verbose;		/* debugging output? (0,1,2,3,4...) */
  hc_boolean sol_binary_out;	/* binary or ASCII output of SH expansion */
  hc_boolean print_spatial;	/* print the spatial solution */
  hc_boolean compute_geoid; 	/* compute and print the geoid */
  hc_boolean print_density_field;	 /* print the scaled density field */
  int solution_mode;	/* velocity or stress */

  int pvel_mode;		/* plate velocity mode */
  HC_PREC pvel_time;		/* time to use */
  hc_boolean remove_nr;		/* remove net rotation from plate models? */
  int solver_kludge_l;		/* for CMB BC tricks */
  int polsol_method;		/* poloidal solver, see HC_POLSOL_ */
  HC_PREC ms_max_growth;	/* refinement criterion for multiple shooting */

  hc_boolean solver_mode;
  hc_boolean visc_init_mode;

  hc_boolean vscan_rlv; /* restrict the v[4] values to
			   something "reasonable" in
			   terms of relative layer
			   strength */
  HC_PREC vscan_em;		/* range for scan */
  HC_PREC vscan_dv;		/* spacing for viscosity scan */
  int vscan_n;		/* how many layers to use */

  HC_PREC elayer[HC_VSCAN_NLAYER_MAX]; /* use full four layers for array */

  hc_boolean read_short_dens_sh, read_short_pvel_sh; /* short SH format for density or plate velocity files
							files? */
  int dd_dens_scale; /* 0: constant scaling
			1: read the density/velocity scaling from file
			2: polynomial applies
		     */
  HC_PREC *rdf,*sdf;
  int ndf;
  struct sh_lms *ref_geoid,*ref_dtopo;

  HC_PREC rlayer[HC_VSCAN_NLAYER_MAX-1];		/* for four
							   layer
							   approaches
							   (first
							   layer
							   radius is
							   CMB
							   radius) */

  hc_boolean print_pt_sol;	/* output of p[6] and t[2] vectors */
  hc_boolean print_kernel_only;
  hc_boolean compute_plates;	/* plate motions from the torque balance,
				   see hc_plates.c */
  char plates_filename[HC_CHAR_LENGTH+1]; /* plate boundaries */
  double plates_ztrac;		/* depth of the tractions [km] */
  double plates_dx;		/* output grid spacing [deg] */
  int plates_lmax_grid;		/* integration grid resolution */
  char plates_merge[HC_CHAR_LENGTH+1]; /* plates to merge, A:B,C:D */
  double plates_amin;		/* merge plates smaller than this [sr] */
  char plates_obs_filename[HC_CHAR_LENGTH+1]; /* observed Euler vectors */
  double plates_fit_amin;	/* plates smaller than this [sr] are not
				   used in the fit measures */

  char main_program_name[HC_CHAR_LENGTH+1];
  char visc_filename[HC_CHAR_LENGTH+1];	/* name of viscosity profile file */
  char pvel_filename[HC_CHAR_LENGTH+1];	/* name of plate velocities file */
  char dens_filename[HC_CHAR_LENGTH+1];	/* name of density model file */
  char prem_model_filename[HC_CHAR_LENGTH+1];	/* PREM model filename */
  char dens_scaling_filename[HC_CHAR_LENGTH+1];	/*  */
  char ref_geoid_file[HC_CHAR_LENGTH+1]; /* reference geoid */
  char ref_dtopo_file[HC_CHAR_LENGTH+1]; /* reference dynamic topography */
};

/* plate velocity structure */
struct pvels{
  int n;
  HC_PREC *t;
  struct  sh_lms *p;
};
/*


  general HAGER & O'CONNELL flow code structure


*/
struct hcs{

  int lmax;			/* max order of fields */
  int sh_type;			/* type of spherical harmonics to use, e.g.
				   HEALPIX or RICK

				*/
  int nrad;			/* number of output radial
				   layers

				   this is determined by the density
				   model

				*/
  HC_PREC *r;			/* non-dim radii */
  HC_PREC *dvisc;		/* viscosity at the density layers */
  /*
    viscosity structure
  */
  int nvis;		/* number of viscosity layers */
  HC_PREC *visc;	/* values of normalized viscosities */
  HC_PREC *rvisc; 	/* radii of normalized viscosities */

  /*
    density contribution
  */
  int inho;		/* number of density layers */
  HC_PREC *dfact; 	/* density factors, derived from layer thickness */
  HC_PREC *rden; 	/* radii of density layers [normalized] */
  HC_PREC rho_top_kg;	/* top density in kg/m^3 */
  struct sh_lms *dens_anom; /*
			      expansions of density
			      anomalies has to be [inho] (if
			      those change, that's OK, no
			      need to call with
			      dens_fac_changed == TRUE)
			    */
  struct sh_lms *dens_anom_orig;
  HC_PREC dens_scale;		/* scale for density file */



  hc_boolean compressible; /*
			     if TRUE, will use PREM
			     densities, else, average
			     mantle density
			   */
  int npb;			/* number of phase boundaries */
  HC_PREC *rpb;	/* radius and F factor for phase
		   boundaries */
  HC_PREC *fpb;
  my_boolean free_slip;  /*
			   include plate velocities?
			   possible, if free_slip is
			   FALSE
			 */

  struct pvels pvel; /*

poloidal and toroidal part of plate motions

(typically only one set, meaning two expansions)

		     */

  struct hc_ps psp;
  int polsol_method;		/* HC_POLSOL_PROPAGATOR or HC_POLSOL_MS */
  struct hc_ms ms;		/* multiple shooting work space */
  hc_boolean save_solution; /* memory intensive speedup in poloidal
			       solution by saving propagator matrices
			       this will also keep the toroidal solution
			       for speedup in case the velocities have not
			       changed between calls to hc_solve
			    */

  /*
    SOLUTION RELATED
  */
  /* poloidal solution */
  struct sh_lms *pol_sol;
  HC_PREC *rho,*rho_zero;	/*
				  density factors
				*/
  HC_HIGH_PREC *rprops,*pvisc,*props,*ppots, /* propagator related */
    *den;
  /*
    propagator related factors as well
  */
  int nprops,nradp2,nvisp1,inho2;
  hc_boolean *qwrite;
  struct sh_lms *tor_sol; /*
			    toroidal solution
			  */
  hc_boolean initialized,const_init,visc_init,dens_init,pvel_init;	/* logic flags */
  hc_boolean orig_danom_saved;
  /* sqrt(l(l+1)) and 1/lfac factors */
  HC_PREC *lfac,*ilfac;
  int lfac_init;
  /* PREM related */
  struct prem_model prem[1];	/* PREM model constants */
  hc_boolean prem_init;
  /*
    constants
  */
  HC_PREC timesc;			/* timescale in [yr] */
  HC_PREC visnor;			/* visocsity for nomalization [Pas] */
  HC_PREC g;			/* gravitational constant */
  HC_PREC gacc;			/* gravitational acceleration  [m/s^2]*/
  HC_PREC re;			/* radius of Earth [m] */
  HC_PREC avg_den_core, avg_den_mantle; /* average densities of
					   core and mantle */
  HC_PREC secyr;		/* seconds per year */
  HC_PREC vel_scale;		/*
				  velocity scale to change from input
				  [cm/yr] to internal
				*/
  HC_PREC stress_scale;		/* to go to MPa */
  HC_PREC r_cmb;		/* radius of CMB */
  /* Legendre functions */
  SH_RICK_PREC *plm;

  /* more logic flags */
  my_boolean spectral_solution_computed, spatial_solution_computed;
};


/*

  solution modes

*/
#define HC_VEL 0		/* compute velocities
				   v_r v_t v_p
				*/
#define HC_RTRACTIONS 1		/* compute tractions
				   trr trt trp  */
#define HC_HTRACTIONS 2		/* compute tractions ttt, ttp, tpp */

/*

  init and assignment modes

*/
#define HC_INIT_E_FROM_FILE 0	/* viscosity */
#define HC_INIT_E_FOUR_LAYERS 1

#define HC_INIT_D_FROM_FILE 0	/* density */
#define HC_RESCALE_D 1

/* different depth dependent initialization */
#define HC_INIT_DD_FROM_FILE 0	/* depth dependent density scaling */
#define HC_INIT_DD_FOUR_LAYERS 1	/*  */

/*

  density scaling modes

*/

#define HC_DD_CONSTANT 0
#define HC_DD_READ_FROM_FILE 1
#define HC_DD_POLYNOMIAL 2


/* plate initialization mode */
#define HC_INIT_P_FROM_FILE 0	/* single plate expansion */
#define HC_INIT_P_FROM_DIRECTORY 1 /* directory with a range of
				      expansions at different times */

#define HC_SOLVER_MODE_DEFAULT 0
#define HC_SOLVER_MODE_VISC_SCAN 1
#define HC_SOLVER_MODE_DYNTOPO_INVERT 2

/*

  declarations

*/
#ifndef GENERATE_PROTO
/* local declarations */
#include "hc_auto_proto.h"
#endif
/*

  macro defintions

*/
/* ordering for spherical coordinates */
#define HC_R 0
#define HC_THETA 1
#define HC_PHI 2
#define HC_TPPROD 3
#define HC_NRNTNP 4

#define HC_X 0
#define HC_Y 1
#define HC_Z 2

/* for solution */
#define HC_RAD 0
#define HC_POL 1
#define HC_TOR 2
/*
  boolean
*/
#ifndef TRUE
#define TRUE 1
#endif
#ifndef FALSE
#define FALSE 0
#endif


/* in-line functions */
#define HC_MEMERROR(x) {fprintf(stderr,"%s: memory allocation error, exiting\n",x);exit(-1);}
#define HC_ERROR(x,y) {fprintf(stderr,"%s: error: %s, exiting\n",x,y);exit(-1);}

#define HC_MIN(x,y) (( (x) < (y)) ? (x) : (y))

/* test for different values, with a tolerance for the precision of HC_PREC */
#if HC_PRECISION == 8
#define HC_DIFFERENT(x,y) ((fabs((x)-(y)) > 1e-5)?(1):(0))
#else
#define HC_DIFFERENT(x,y) ((fabs((x)-(y)) > 1e-7)?(1):(0))
#endif


#ifndef HC_FLT_MAX
#define HC_FLT_MAX 1e20
#endif
#ifndef HC_FLT_MIN
#define HC_FLT_MIN -1e20
#endif

#ifndef THETA2LAT
#define THETA2LAT(x) ( (90.0 - RAD2DEG(x)) )
#endif

#ifndef LAT2THETA
#define LAT2THETA(x) ( (90.0 - (x))*PIOVERONEEIGHTY )
#endif

#ifndef PHI2LON
#define PHI2LON(x) ( RAD2DEG(x) )
#endif

#ifndef LON2PHI
#define LON2PHI(x) ( DEG2RAD(x) )
#endif
/*
  convert depth (>0) in km to non-dimensionalizd radius
*/
#define HC_ND_RADIUS(x) (1.0-((x)/HC_RE_KM))
/*
  the other way around
*/
#define HC_Z_DEPTH(x) ((HC_RE_KM * (1.0-(x))))


#define __HC_READ_HEADER_FILE__
#endif
