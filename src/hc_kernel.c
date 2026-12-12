#include "hc.h"
/*

  GEOID AND RADIAL TRACTION KERNELS

  Written by Claude (Anthropic) in collaboration with Thorsten Becker,
  December 2026, following the kernel computation of the Fortran code
  advect3 by Bernhard Steinberger (kernel.f, input iformat < 0).

  Selected with -pk. For each density layer i of the model, a unit
  density anomaly (all degrees, m = 0) is placed at that layer, and the
  poloidal problem is solved with hc_polsol in kernel mode, with the
  surface boundary condition of the run (free slip, or no slip without
  plate velocities) and either poloidal solver. Since the problem is
  linear and the response does not depend on m, the responses at the
  surface and the CMB for all layers and degrees define kernels that
  give the geoid and the radial tractions of any density model with the
  same layering.

  Three dimensionless kernels are computed for each layer i and degree
  l = 1 ... lmax of the density model:

  geoid:                     K_N(l,i) = N (2l+1) g / (4 pi G R drho dr_i)
  surface radial traction:   K_S(l,i) = s_surface / (drho g dr_i)
  CMB radial traction:       K_C(l,i) = s_cmb / (drho g dr_i)

  N [m] is the geoid and s [Pa] the radial traction, as hc writes them
  (geoid.ab, and -rtrac), for a density anomaly drho [kg/m^3] in layer i
  of thickness dr_i [m], the thickness hc assigns to the layer (from the
  midpoints between layers, see hc_assign_density). g is the constant
  gravitational acceleration, G the gravitational constant and R the
  Earth radius used by hc.

  With these definitions, the geoid and the radial tractions of a
  density model with coefficients drho_lm(i) [kg/m^3] are

  N_lm = 4 pi G R / ((2l+1) g) sum_i K_N(l,i) drho_lm(i) dr_i
  s_lm = g sum_i K(l,i) drho_lm(i) dr_i,  K = K_S or K_C

  which is what hc computes directly for the same model and boundary
  conditions (checked in test/run_test.sh). The factor in front of the
  geoid sum is 3/((2l+1) rho_mean) with rho_mean = 3 g / (4 pi G R),
  5.6144 g/cm^3 for the constants of hc; with it, a thin layer at
  radius r whose density anomaly is not compensated by any boundary
  deformation would have K_N = (r/R)^(l+2). The Fortran code uses the
  mean density of the Earth, 5.51435 g/cm^3, so its geoid kernels are
  smaller by the factor 1.0181. K_S is defined as its radial stress
  kernel (input iformat = -3 there). With matched constants, the
  kernels of both codes agreed to the 7 digits the Fortran code writes
  (tests 12/2026).

  The degree one geoid is zero by construction in hc (center of mass
  reference frame), so K_N is zero for l = 1.

  Before 12/2026, -pk computed the solution for a unit load at one
  fixed density layer (the second) and wrote the geoid at all output
  layers to geoidk.dat.

*/

/*

  compute the kernels

  kern[HC_NKERNEL * inho * (lmax+1)], lmax of the density model: kernel
  type itype (HC_KERNEL_GEOID, HC_KERNEL_RTRAC_SURF, HC_KERNEL_RTRAC_CMB)
  for density layer i and degree l is at

  kern[(itype * inho + i) * (lmax+1) + l]

  with l = 0 set to zero

*/
void hc_compute_kernels(struct hcs *hc, hc_boolean free_slip,
			HC_PREC *kern, hc_boolean verbose)
{
  struct sh_lms *pol_sol = NULL;
  int nsh_pol,lmax,lmaxp1,i,l,n,os_surf,os_cmb;
  HC_PREC value[2],fac[HC_NKERNEL],resp[HC_NKERNEL];

  if(!hc->initialized){
    HC_ERROR("hc_compute_kernels","hc structure not initialized");
  }
  lmax = hc->dens_anom[0].lmax;
  lmaxp1 = lmax + 1;
  /*
    room for the poloidal solution at all layers
  */
  nsh_pol = 6 * hc->nradp2;
  sh_allocate_and_init(&pol_sol,nsh_pol,lmax,hc->sh_type,0,verbose,FALSE);
  n = HC_NKERNEL * hc->inho * lmaxp1;
  for(i=0;i < n;i++){
    kern[i] = 0.0;
  }
  os_surf = (hc->nradp2 - 1) * 6;	/* surface layer in pol_sol */
  os_cmb = 0;				/* CMB layer */
  if(verbose){
    fprintf(stderr,"hc_compute_kernels: %i density layers, lmax %i, %s surface\n",
	    hc->inho,lmax,(free_slip)?("free slip"):("no slip"));
    fprintf(stderr,"hc_compute_kernels: G %.10e m^3/kg/s^2, R %.10e m, g %.10e m/s^2\n",
	    (double)hc->g,(double)hc->re,(double)(hc->gacc/100.0));
  }
  for(i=0;i < hc->inho;i++){
    /*
      unit density anomaly at layer i, m = 0, all l; the level
      structure is set up in the first call
    */
    hc_polsol(hc,hc->nrad,hc->r,hc->inho,hc->dfact,(i == 0),
	      hc->dens_anom,hc->compressible,hc->npb,hc->rpb,hc->fpb,
	      free_slip,NULL,pol_sol,FALSE,NULL,hc->save_solution,
	      (verbose > 1),i);
    for(l=1;l <= lmax;l++){
      hc_kernel_factors(hc,i,l,fac);
      /* surface potential, gives the geoid */
      sh_get_coeff((pol_sol+os_surf+4),l,0,0,FALSE,value);
      resp[HC_KERNEL_GEOID] = value[0];
      /* radial stress y3 at the surface and the CMB */
      sh_get_coeff((pol_sol+os_surf+2),l,0,0,FALSE,value);
      resp[HC_KERNEL_RTRAC_SURF] = value[0];
      sh_get_coeff((pol_sol+os_cmb+2),l,0,0,FALSE,value);
      resp[HC_KERNEL_RTRAC_CMB] = value[0];
      hc_store_kernel(kern,hc->inho,lmaxp1,i,l,resp,fac);
    }
  }
  /* degree one geoid is zero by construction */
  for(i=0;i < hc->inho;i++){
    kern[(HC_KERNEL_GEOID * hc->inho + i) * lmaxp1 + 1] = 0.0;
  }
  sh_free_expansion(pol_sol,nsh_pol);
  if(verbose){
    fprintf(stderr,"hc_compute_kernels: done\n");
  }
}
/*

  factors that convert the solution for a unit density coefficient at
  layer i and degree l into the dimensionless kernels, see the comments
  at the top of this file

  the unit coefficient corresponds to rho_scale g/cm^3, the solution
  is converted to m (geoid) and Pa (radial tractions) as for the
  regular hc output

*/
void hc_kernel_factors(struct hcs *hc, int i, int l, HC_PREC *fac)
{
  HC_PREC drho,dr,g,rsurf,rcmb;

  drho = 1000.0 * hc->psp.rho_scale;	/* kg/m^3 */
  dr = hc->dfact[i] * hc->rden[i] * hc->re;	/* layer thickness [m] */
  g = hc->gacc / 100.0;			/* m/s^2 */
  rsurf = hc->r[hc->nradp2 - 1];
  rcmb = hc->r[0];
  fac[HC_KERNEL_GEOID] = hc->psp.geoid_factor * (2.0 * (HC_PREC)l + 1.0) * g /
    (4.0 * HC_PI * hc->g * hc->re * drho * dr);
  fac[HC_KERNEL_RTRAC_SURF] = hc->stress_scale / rsurf * 1.0e6 / (drho * g * dr);
  fac[HC_KERNEL_RTRAC_CMB] = hc->stress_scale / rcmb * 1.0e6 / (drho * g * dr);
}
/*

  store one set of kernel values

*/
void hc_store_kernel(HC_PREC *kern, int inho, int lmaxp1, int i, int l,
		     HC_PREC *resp, HC_PREC *fac)
{
  int itype;

  for(itype=0;itype < HC_NKERNEL;itype++){
    kern[(itype * inho + i) * lmaxp1 + l] = resp[itype] * fac[itype];
  }
}
/*

  write the kernels, one file per type. format:

  first line: number of density layers, lmax
  then for each density layer, from the bottom up:
  depth [km]  layer thickness [km]  K(l=1) K(l=2) ... K(l=lmax)

*/
void hc_print_kernels(struct hcs *hc, HC_PREC *kern, hc_boolean verbose)
{
  int itype,lmax,lmaxp1;
  char *filename[HC_NKERNEL];
  FILE *out;

  filename[HC_KERNEL_GEOID] = HC_GEOID_KERNEL_FILE;
  filename[HC_KERNEL_RTRAC_SURF] = HC_RTRAC_SURF_KERNEL_FILE;
  filename[HC_KERNEL_RTRAC_CMB] = HC_RTRAC_CMB_KERNEL_FILE;
  lmax = hc->dens_anom[0].lmax;
  lmaxp1 = lmax + 1;
  for(itype=0;itype < HC_NKERNEL;itype++){
    out = hc_fopen(filename[itype],"w","hc_print_kernels","hc");
    hc_print_kernel_type(hc,(kern + itype * hc->inho * lmaxp1),lmax,out);
    fclose(out);
    if(verbose){
      fprintf(stderr,"hc_print_kernels: written to %s\n",filename[itype]);
    }
  }
}
/*

  write one kernel type, kern[inho * (lmax+1)]

*/
void hc_print_kernel_type(struct hcs *hc, HC_PREC *kern, int lmax, FILE *out)
{
  int i,l,lmaxp1;
  HC_PREC dr;

  lmaxp1 = lmax + 1;
  fprintf(out,"%i %i\n",hc->inho,lmax);
  for(i=0;i < hc->inho;i++){
    dr = hc->dfact[i] * hc->rden[i] * HC_RE_KM;
    fprintf(out,"%.6f %.6f",(double)HC_Z_DEPTH(hc->rden[i]),(double)dr);
    for(l=1;l <= lmax;l++){
      fprintf(out," %.10e",(double)kern[i * lmaxp1 + l]);
    }
    fprintf(out,"\n");
  }
}
/*

  kernel mode of hc: compute and write the kernels

*/
void hc_run_kernels(struct hcs *hc, hc_boolean free_slip, hc_boolean verbose)
{
  HC_PREC *kern = NULL;
  int n;

  n = HC_NKERNEL * hc->inho * (hc->dens_anom[0].lmax + 1);
  hc_vecalloc(&kern,n,"hc_run_kernels");
  hc_compute_kernels(hc,free_slip,kern,verbose);
  hc_print_kernels(hc,kern,verbose);
  free(kern);
}
