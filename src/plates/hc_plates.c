#include "hc.h"
#include <time.h>
/*

  PLATE MOTIONS FROM THE TORQUE BALANCE ON RIGID PLATES

  Written by Claude (Anthropic) in collaboration with Thorsten Becker
  (thwbecker@post.harvard.edu), December 2026, replacing the earlier
  hcplates code (now in old/hcplates). Selected with -plates.

  The method follows Ricard and Vigny (1989), Lithgow-Bertelloni and
  Richards (1998) and Becker and O'Connell (2001, G3,
  10.1029/2001GC000171), in short:

  For rigid plates i = 1 ... N with Euler vectors w_i, the horizontal
  tractions t on the base of the plates (evaluated at depth ztrac, 100
  km by default, to avoid the singular stresses at plate boundaries)
  are, because the flow problem is linear, the sum of the tractions due
  to the density anomalies with a fixed surface, t_d, and of the
  tractions due to the motion of each plate about each axis with unit
  rate, weighted by w_i. Zero net torque on each plate,

  T_i = int_plate_i r x t dA = 0,

  gives 3N equations

  P w = - T_d

  where T_d are the driving torques of t_d and column (j,k) of the
  interaction matrix P holds the torques on all plates due to a unit
  rotation of plate j about axis k. With radial viscosity variations and
  a free slip CMB, a rotation of all plates together drives a rigid
  rotation of the whole mantle without stresses, so P has a three
  dimensional null space. The system is solved by singular value
  decomposition, and the net rotation is removed afterwards, which gives
  the Euler vectors in the no net rotation frame.

  Steps (all flow solutions with hc_solve, i.e. either poloidal solver,
  and the regular density, viscosity and layer setup of hc):

  1) plate outlines and their rasterization on a Gauss grid for degree
  lmax_grid (expansion of the plate velocities, plate matrices Q_i)
  and on a regular grid (output), see hc_plates_geom.c

  2) poloidal/toroidal expansions up to the solution lmax of the
  velocity fields e_k x r inside plate j and zero outside, by vector
  spherical harmonic analysis on the Gauss grid, following R.
  O'Connell's plvel2sh (expansion degree decoupled from the grid
  degree, sums only over the points of each plate)

  3) for each of these 3N fields, a flow solution without density
  anomalies and with that surface velocity, and the torques of its
  tractions at depth ztrac on all plates (column of P); and one flow
  solution with the density anomalies and zero surface velocity for
  the driving torques. The torques are the inner products of the
  band limited tractions with the unit rotation fields, i.e. sums of
  products of expansion coefficients (no grid integration)

  The tractions at ztrac are obtained by propagating the solution
  from the closest output layer below ztrac with the analytical
  propagators; there are no sources in between, so this is exact.

  4) singular value decomposition of P, removal of the net rotation

  5) output: Euler vectors, driving torques, P, plate velocities and
  plate ids on a regular grid, the plate boundaries as used, the
  predicted velocities as poloidal/toroidal expansion in the format
  of -pvel; hc then computes the regular solution with these
  velocities as surface boundary condition

  Observed plate motions: Euler vectors given with -pobs are matched to
  the plates by code and moved into the no net rotation frame of the
  geometry; alternatively, plate velocities given with -pvel are not
  used as boundary condition but as observations, from which best fit
  Euler vectors are computed. The fit measures (plate_fit.dat) can leave
  out small plates (-pfmin).

  See doc/plates.md for the method, the tests, and references.

  Units: Euler vectors in deg/Myr, torques in N m.

*/

/*

  main routine of the plate computation, called from hc.c. pvel holds
  the surface velocity expansions (2, lmax of the solution) on input
  and the predicted plate velocities on output

*/
static void hc_plates_timing(char *stage, clock_t *c0, hc_boolean verbose)
{
  clock_t c1;

  c1 = clock();
  if(verbose)
    fprintf(stderr,"hc_plates_run: %-28s %8.2f s CPU\n",stage,
	    (double)(c1 - *c0)/CLOCKS_PER_SEC);
  *c0 = c1;
}
void hc_plates_run(struct hcs *hc, struct hc_parameters *p,
		   struct sh_lms *pvel)
{
  struct hc_plates pl[1];
  clock_t c0;

  hc_plates_init(pl);
  pl->ztrac = p->plates_ztrac;
  pl->fit_amin = p->plates_fit_amin;
  pl->dx = p->plates_dx;
  pl->lmax_grid = p->plates_lmax_grid;
  pl->lmax = pvel[0].lmax;
  if(pl->lmax_grid < 2*pl->lmax+1){
    pl->lmax_grid = 2*pl->lmax+1;
    fprintf(stderr,"hc_plates_run: increasing the integration grid degree to %i\n",
	    pl->lmax_grid);
  }
  if(pl->lmax > hc->lfac_init)
    hc_init_l_factors(hc,pl->lmax);
  c0 = clock();
  hc_plates_read(p->plates_filename,pl,p->verbose);
  if(p->plates_merge[0])
    hc_plates_merge(pl,p->plates_merge,p->verbose);
  if(p->plates_amin > 0)
    hc_plates_merge_small(pl,p->plates_amin,p->verbose);
  hc_plates_timing("geometry",&c0,p->verbose);
  hc_plates_grids(hc,pl,p->verbose);
  hc_plates_timing("grids",&c0,p->verbose);
  hc_plates_unit_rotations(hc,pl,p->verbose);
  hc_plates_timing("unit rotation expansions",&c0,p->verbose);
  if(p->plates_obs_filename[0])	/* observed Euler vectors from -pobs */
    hc_plates_read_obs(pl,p->plates_obs_filename,p->verbose);
  else if(p->platebc)		/* observed velocities from -pvel */
    hc_plates_observed(hc,pl,pvel,p->verbose);
  hc_plates_torques(hc,p,pl);
  hc_plates_timing("flow solutions and torques",&c0,p->verbose);
  hc_plates_solve(pl,p->verbose);
  hc_plates_output(hc,pl,p->verbose);
  hc_plates_predicted_pvel(hc,pl,pvel,p->verbose);
  hc_plates_timing("solve and output",&c0,p->verbose);
  hc_plates_free(pl);
}
/*

  set up the Gauss grid (integration, analysis) and the regular output
  grid, and the plate inertia type matrices Q_i = int (I - r r^T) dA

*/
void hc_plates_grids(struct hcs *hc, struct hc_plates *pl, hc_boolean verbose)
{
  int i,j,k,nlat,nlon,nnone,nmult,ip,*k3;
  double *lat,dlon,wsum,*q,*x,*dmax,dot;
  struct rick_module *rick;

  /* Gauss grid of the analysis expansions */
  sh_allocate_and_init(&pl->gexp,2,pl->lmax_grid,hc->sh_type,1,verbose,FALSE);
  rick = &(pl->gexp[0].rick);
  nlat = rick->nlat;
  nlon = rick->nlon;
  pl->ng = nlat*nlon;
  if(pl->ng != pl->gexp[0].npoints)
    HC_ERROR("hc_plates_grids","unexpected number of grid points");
  lat = (double *)malloc(sizeof(double)*nlat);
  pl->gid = (int *)malloc(sizeof(int)*pl->ng);
  pl->gx = (double *)malloc(sizeof(double)*3*pl->ng);
  pl->gw = (double *)malloc(sizeof(double)*pl->ng);
  if((!lat)||(!pl->gid)||(!pl->gx)||(!pl->gw))
    HC_MEMERROR("hc_plates_grids");
  for(i=0;i < nlat;i++)
    lat[i] = 90.0 - (double)rick->gauss_theta[i]/PIOVERONEEIGHTY;
  dlon = (double)rick->dphi/PIOVERONEEIGHTY;
  hc_plates_rasterize(pl,nlat,lat,nlon,0.0,dlon,pl->gid,&nnone,&nmult);
  if(verbose)
    fprintf(stderr,"hc_plates_grids: Gauss grid L=%i (%i x %i): %i points in no plate, %i in more than one\n",
	    pl->lmax_grid,nlat,nlon,nnone,nmult);
  if(nnone || nmult){
    /* gaps or overlaps (possible for closed outline input) */
    fprintf(stderr,"hc_plates_grids: %i grid points in no plate and %i in more than one plate,\n",
	    nnone,nmult);
    HC_ERROR("hc_plates_grids","the plate outlines have gaps or overlap, check the plate boundaries");
  }
  wsum = 0.0;
  for(i=0;i < nlat;i++){
    for(j=0;j < nlon;j++){
      k = i*nlon+j;
      hc_plates_lonlat2x(j*dlon,lat[i],(pl->gx+3*k));
      pl->gw[k] = (double)rick->gauss_w[i]*(double)rick->dphi;
      wsum += pl->gw[k];
    }
  }
  if(verbose)
    fprintf(stderr,"hc_plates_grids: sum of integration weights / 4 pi = %.12f\n",
	    wsum/(4.0*HC_PI));
  free(lat);
  /* Q_i matrices and grid areas */
  pl->qmat = (double *)calloc(9*pl->np,sizeof(double));
  k3 = (int *)calloc(pl->np,sizeof(int));
  if((!pl->qmat)||(!k3))
    HC_MEMERROR("hc_plates_grids");
  for(k=0;k < pl->ng;k++){
    ip = pl->gid[k];
    q = pl->qmat + 9*ip;
    x = pl->gx + 3*k;
    for(i=0;i < 3;i++)
      for(j=0;j < 3;j++)
	q[i*3+j] += pl->gw[k]*(((i==j)?(1.0):(0.0)) - x[i]*x[j]);
  }
  /* a grid point inside each plate, closest to its centroid, for
     labels */
  pl->lpos = (double *)calloc(3*pl->np,sizeof(double));
  dmax = (double *)malloc(sizeof(double)*pl->np);
  if((!pl->lpos)||(!dmax))
    HC_MEMERROR("hc_plates_grids");
  for(k=0;k < pl->ng;k++)
    for(i=0;i < 3;i++)
      pl->lpos[3*pl->gid[k]+i] += pl->gw[k]*pl->gx[3*k+i];
  for(ip=0;ip < pl->np;ip++)
    dmax[ip] = -2.0;
  for(k=0;k < pl->ng;k++){
    ip = pl->gid[k];
    x = pl->gx + 3*k;
    dot = x[0]*pl->lpos[3*ip] + x[1]*pl->lpos[3*ip+1] + x[2]*pl->lpos[3*ip+2];
    if(dot > dmax[ip]){
      dmax[ip] = dot;
      k3[ip] = k;
    }
  }
  for(ip=0;ip < pl->np;ip++)
    for(i=0;i < 3;i++)
      pl->lpos[3*ip+i] = pl->gx[3*k3[ip]+i];
  free(dmax);
  free(k3);
  /* regular output grid, cell centers; the spacing is adjusted to
     divide 180 deg */
  pl->nrlat = (int)(180.0/pl->dx + 0.5);
  if(pl->nrlat < 1)
    pl->nrlat = 1;
  if(fabs(180.0/(double)pl->nrlat - pl->dx) > 1e-10){
    fprintf(stderr,"hc_plates_grids: output grid spacing changed from %g to %g deg\n",
	    pl->dx,180.0/(double)pl->nrlat);
    pl->dx = 180.0/(double)pl->nrlat;
  }
  pl->nrlon = 2*pl->nrlat;
  lat = (double *)malloc(sizeof(double)*pl->nrlat);
  pl->rid = (int *)malloc(sizeof(int)*pl->nrlat*pl->nrlon);
  if((!lat)||(!pl->rid))
    HC_MEMERROR("hc_plates_grids");
  for(i=0;i < pl->nrlat;i++)
    lat[i] = -90.0 + (i+0.5)*pl->dx;
  hc_plates_rasterize(pl,pl->nrlat,lat,pl->nrlon,0.5*pl->dx,pl->dx,pl->rid,&nnone,&nmult);
  if(verbose || nnone || nmult)
    fprintf(stderr,"hc_plates_grids: %soutput grid %g deg: %i points in no plate (id 0), %i in more than one\n",
	    (nnone || nmult)?("warning: "):(""),pl->dx,nnone,nmult);
  free(lat);
}
/*

  theta and phi unit vectors at position x (unit vector)

*/
void hc_plates_local_basis(double *x, double *eth, double *eph)
{
  double rho,cphi,sphi;

  rho = sqrt(x[0]*x[0]+x[1]*x[1]);
  if(rho < 1.0e-15){		/* pole, any phi */
    cphi = 1.0;
    sphi = 0.0;
  }else{
    cphi = x[0]/rho;
    sphi = x[1]/rho;
  }
  eth[0] = x[2]*cphi;
  eth[1] = x[2]*sphi;
  eth[2] = -rho;
  eph[0] = -sphi;
  eph[1] = cphi;
  eph[2] = 0.0;
}
/*

  cross product c = a x b

*/
void hc_plates_cross(double *a, double *b, double *c)
{
  c[0] = a[1]*b[2] - a[2]*b[1];
  c[1] = a[2]*b[0] - a[0]*b[2];
  c[2] = a[0]*b[1] - a[1]*b[0];
}
/*

  copy coefficients l <= min(lmax) between expansions of different
  lmax, internal convention; dst is cleared first

*/
void hc_plates_copy_exp(struct sh_lms *src, struct sh_lms *dst)
{
  int l,m,lmax;
  HC_CPREC value[2];

  sh_clear_alm(dst);
  lmax = (src->lmax < dst->lmax)?(src->lmax):(dst->lmax);
  for(l=0;l <= lmax;l++){
    for(m=0;m <= l;m++){
      sh_get_coeff(src,l,m,2,FALSE,value);
      sh_write_coeff(dst,l,m,(m == 0)?(0):(2),FALSE,value);
    }
  }
}
/*

  poloidal/toroidal expansions of the unit rotations: velocity e_k x r
  inside plate j, zero outside, for 1 deg/Myr

  Vector spherical harmonic analysis on the Gauss grid of degree
  lmax_grid, as in Rick O'Connell's vshd2c (Gauss quadrature in latitude,
  Fourier sums in longitude, normalized vector harmonics with mean
  square one), but with the expansion degree (the lmax of the solution)
  decoupled from the grid degree, as in his plvel2sh: the Legendre
  functions are computed only up to lmax, and the longitude sums only for
  m <= lmax, by direct summation over the points of each plate (the
  fields vanish outside), for all three axes at once. The total work is
  therefore about that of three full grid transforms, independent of
  the number of plates. The coefficients are identical to those of a
  full analysis on the same grid, truncated at lmax.

  ucoef holds the coefficients with the vector harmonic normalization,
  upvel the same scaled as plate velocities in hc (divided by
  sqrt(l(l+1))).

*/
void hc_plates_unit_rotations(struct hcs *hc, struct hc_plates *pl,
			      hc_boolean verbose)
{
  struct sh_lms *el = NULL;
  struct rick_module *rk,*rkl;
  SH_RICK_PREC *plm,*dplm,*theta;
  int lmax,lmsize,nlat,nlon,i,j,k,m,l,ip,jidx,c,npts,ig,cs,cm;
  double *tc,*ts,*f,*x,ek[3],v[3],eth[3],eph[3],vt,vp,dfact,dpdt,dpdp,
    xc,xs,yc,ys,*u,norm0,norm;
  HC_CPREC value[2];

  lmax = pl->lmax;
  lmsize = (lmax+1)*(lmax+2)/2;
  pl->ncoef = 2*lmsize;
  rk = &(pl->gexp[0].rick);	/* fine grid */
  nlat = rk->nlat;
  nlon = rk->nlon;
  /* Legendre functions up to lmax at the latitudes of the fine grid */
  sh_allocate_and_init(&el,1,lmax,hc->sh_type,1,FALSE,FALSE);
  rkl = &(el[0].rick);
  theta = (SH_RICK_PREC *)malloc(sizeof(SH_RICK_PREC)*nlat);
  plm = (SH_RICK_PREC *)malloc(sizeof(SH_RICK_PREC)*lmsize*nlat);
  dplm = (SH_RICK_PREC *)malloc(sizeof(SH_RICK_PREC)*lmsize*nlat);
  tc = (double *)malloc(sizeof(double)*(lmax+1)*nlon);
  ts = (double *)malloc(sizeof(double)*(lmax+1)*nlon);
  f = (double *)malloc(sizeof(double)*12*(lmax+1)); /* 3 axes, x/y, cos/sin */
  pl->ucoef = (double *)calloc(3*pl->np*2*pl->ncoef,sizeof(double));
  if((!theta)||(!plm)||(!dplm)||(!tc)||(!ts)||(!f)||(!pl->ucoef))
    HC_MEMERROR("hc_plates_unit_rotations");
  for(i=0;i < nlat;i++)
    theta[i] = rk->gauss_theta[i];
  rick_compute_allplm_reg(lmax,1,plm,dplm,rkl,theta,nlat);
  for(m=0;m <= lmax;m++){
    for(j=0;j < nlon;j++){
      tc[m*nlon+j] = cos(m*j*(double)rk->dphi);
      ts[m*nlon+j] = sin(m*j*(double)rk->dphi);
    }
  }
  norm0 = 1.0/(double)nlon;	/* Fourier normalization of Rick's code */
  norm = 2.0/(double)nlon;
  for(ip=0;ip < pl->np;ip++){
    for(i=0;i < nlat;i++){
      /* longitude sums for the three axes on this latitude */
      for(k=0;k < 12*(lmax+1);k++)
	f[k] = 0.0;
      npts = 0;
      for(j=0;j < nlon;j++){
	ig = i*nlon+j;
	if(pl->gid[ig] != ip)
	  continue;
	npts++;
	x = pl->gx + 3*ig;
	hc_plates_local_basis(x,eth,eph);
	for(k=0;k < 3;k++){
	  ek[0] = ek[1] = ek[2] = 0.0;
	  ek[k] = 1.0;
	  hc_plates_cross(ek,x,v);
	  vt = v[0]*eth[0] + v[1]*eth[1] + v[2]*eth[2];
	  vp = v[0]*eph[0] + v[1]*eph[1] + v[2]*eph[2];
	  for(m=0;m <= lmax;m++){
	    cm = (k*4)*(lmax+1) + m;
	    f[cm] += vt*tc[m*nlon+j];			/* x cos */
	    f[cm+(lmax+1)] += vt*ts[m*nlon+j];		/* x sin */
	    f[cm+2*(lmax+1)] += vp*tc[m*nlon+j];	/* y cos */
	    f[cm+3*(lmax+1)] += vp*ts[m*nlon+j];	/* y sin */
	  }
	}
      }
      if(!npts)
	continue;
      /* Legendre sums, as in rick_shd2c_pre */
      for(l=1;l <= lmax;l++){
	for(m=0;m <= l;m++){
	  jidx = l*(l+1)/2 + m;
	  dfact = (double)rk->gauss_w[i]*(double)rkl->ell_factor[l-1]/((m == 0)?(2.0):(4.0));
	  dfact *= (m == 0)?(norm0):(norm);
	  dpdt = (double)dplm[i*lmsize+jidx];
	  dpdp = (double)m*(double)plm[i*lmsize+jidx]/(double)rk->sin_theta[i];
	  for(k=0;k < 3;k++){
	    cm = (k*4)*(lmax+1) + m;
	    xc = f[cm];
	    xs = f[cm+(lmax+1)];
	    yc = f[cm+2*(lmax+1)];
	    ys = f[cm+3*(lmax+1)];
	    u = pl->ucoef + (3*ip+k)*2*pl->ncoef;
	    u[2*jidx]   += (dpdt*xc - dpdp*ys)*dfact;	/* poloidal A */
	    u[2*jidx+1] += (dpdt*xs + dpdp*yc)*dfact;	/* poloidal B */
	    u[pl->ncoef+2*jidx]   += (-dpdp*xs - dpdt*yc)*dfact; /* toroidal A */
	    u[pl->ncoef+2*jidx+1] += ( dpdp*xc - dpdt*ys)*dfact; /* toroidal B */
	  }
	}
      }
    }
  }
  /* expansions in the plate velocity convention of hc */
  sh_allocate_and_init(&pl->upvel,6*pl->np,lmax,hc->sh_type,1,FALSE,FALSE);
  for(c=0;c < 3*pl->np;c++){
    for(cs=0;cs < 2;cs++){
      u = pl->ucoef + c*2*pl->ncoef + cs*pl->ncoef;
      for(l=1;l <= lmax;l++){
	for(m=0;m <= l;m++){
	  jidx = l*(l+1)/2 + m;
	  value[0] = u[2*jidx]*(double)hc->ilfac[l];
	  value[1] = u[2*jidx+1]*(double)hc->ilfac[l];
	  sh_write_coeff((pl->upvel+2*c+cs),l,m,(m == 0)?(0):(2),FALSE,value);
	}
      }
    }
  }
  sh_free_expansion(el,1);
  free(theta);
  free(plm);
  free(dplm);
  free(tc);
  free(ts);
  free(f);
  if(verbose)
    fprintf(stderr,"hc_plates_unit_rotations: %i unit rotation fields expanded to lmax %i on a degree %i grid\n",
	    3*pl->np,lmax,pl->lmax_grid);
}
/*

  viscosity layer index for radius r (non-dim)

*/
static int hc_plates_visc_layer(struct hcs *hc, double r)
{
  int i;

  for(i=hc->nvis-1;i > 0;i--)
    if(r >= hc->rvisc[i])
      return i;
  return 0;
}
/*

  horizontal traction expansions at radius rt [MPa] from the current
  solution (hc->pol_sol, hc->tor_sol), by propagation from the closest
  output layer below; tpol, ttor are expansions with lmax of the solution

*/
void hc_plates_traction_at_r(struct hcs *hc, double rt, int lmax,
			     struct sh_lms *tpol, struct sh_lms *ttor)
{
  int k,l,m,ab,iv,c,d;
  HC_CPREC value[2],y[2][4],t[2][2],yn[4],tn[2];
  double p16[16],r1,r2,rb,visc,dl,e1,e2,el,coef,scale,lf;

  k = 0;			/* layer below rt */
  while((k+1 < hc->nradp2)&&(hc->r[k+1] <= rt + 1.0e-12))
    k++;
  /* the propagation is exact only without sources in between */
  for(l=0;l < hc->npb;l++){
    if((hc->rpb[l] > hc->r[k] + 1.0e-12)&&(hc->rpb[l] < rt - 1.0e-12)){
      fprintf(stderr,"hc_plates_traction_at_r: phase boundary at r = %g between the layer at %g and the traction depth, not implemented\n",
	      (double)hc->rpb[l],(double)hc->r[k]);
      exit(-1);
    }
  }
  sh_clear_alm(tpol);
  sh_clear_alm(ttor);
  scale = hc->stress_scale/rt;	/* non-dim to MPa */
  for(l=1;l <= lmax;l++){
    el = (double)l;
    lf = (double)hc->lfac[l];
    for(m=0;m <= l;m++){
      for(c=0;c < 4;c++){
	sh_get_coeff((hc->pol_sol+6*k+c),l,m,2,FALSE,value);
	y[0][c] = value[0];
	y[1][c] = value[1];
      }
      for(c=0;c < 2;c++){
	sh_get_coeff((hc->tor_sol+2*k+c),l,m,2,FALSE,value);
	t[0][c] = value[0];
	t[1][c] = value[1];
      }
      /* propagate from r[k] to rt, through viscosity interfaces */
      r1 = hc->r[k];
      while(r1 < rt - 1.0e-12){
	iv = hc_plates_visc_layer(hc,r1+1.0e-12);
	rb = (iv+1 < hc->nvis)?(hc->rvisc[iv+1]):(2.0);
	r2 = (rb < rt)?(rb):(rt);
	visc = hc->visc[iv];
	hc_evalpa(l,r1,r2,visc,p16);
	dl = log(r2/r1);
	e1 = exp(el*dl);
	e2 = exp(-(el+1.0)*dl);
	coef = 1.0/(2.0*el+1.0);
	for(ab=0;ab < 2;ab++){
	  for(c=0;c < 4;c++){
	    yn[c] = 0.0;
	    for(d=0;d < 4;d++)
	      yn[c] += p16[c*4+d]*y[ab][d];
	  }
	  for(c=0;c < 4;c++)
	    y[ab][c] = yn[c];
	  tn[0] = coef*(((el+2.0)*e1 + (el-1.0)*e2)*t[ab][0] + (e1-e2)/visc*t[ab][1]);
	  tn[1] = coef*((el+2.0)*(el-1.0)*visc*(e1-e2)*t[ab][0] + ((el-1.0)*e1 + (el+2.0)*e2)*t[ab][1]);
	  t[ab][0] = tn[0];
	  t[ab][1] = tn[1];
	}
	r1 = r2;
      }
      value[0] = y[0][3]*lf*scale;
      value[1] = y[1][3]*lf*scale;
      sh_write_coeff(tpol,l,m,(m == 0)?(0):(2),FALSE,value);
      value[0] = t[0][1]*lf*scale;
      value[1] = t[1][1]*lf*scale;
      sh_write_coeff(ttor,l,m,(m == 0)?(0):(2),FALSE,value);
    }
  }
}
/*

  torques [N m] on all plates (tq[3*np]) of the horizontal tractions at
  ztrac of the current solution, exerted by the mantle on the plate base
  (outward normal -r, so the traction is -sigma_rh)

  The component k of the torque on plate j is

  T_jk = int_plate_j (r x t) . e_k dA = r^3 int t . v_jk dOmega

  where v_jk = e_k x r inside plate j (the unit rotation field). Since
  the tractions are band limited to lmax, this integral is exactly the
  sum over the products of the vector harmonic coefficients up to lmax
  (times 4 pi for harmonics with mean square one), without a grid. P is
  then symmetric by construction.

*/
void hc_plates_torques_of_solution(struct hcs *hc, struct hc_plates *pl,
				   double *tq)
{
  struct sh_lms *texp = NULL;
  double *tc,*u,fac,sum;
  int c,cs,l,m,jidx,q;
  HC_CPREC value[2];

  sh_allocate_and_init(&texp,2,pl->lmax,hc->sh_type,1,FALSE,FALSE);
  hc_plates_traction_at_r(hc,pl->rtrac,pl->lmax,(texp+0),(texp+1));
  tc = (double *)calloc(2*pl->ncoef,sizeof(double));
  if(!tc)
    HC_MEMERROR("hc_plates_torques_of_solution");
  for(cs=0;cs < 2;cs++){
    for(l=1;l <= pl->lmax;l++){
      for(m=0;m <= l;m++){
	jidx = l*(l+1)/2 + m;
	sh_get_coeff((texp+cs),l,m,2,FALSE,value);
	tc[cs*pl->ncoef+2*jidx] = value[0];
	tc[cs*pl->ncoef+2*jidx+1] = (m == 0)?(0.0):(value[1]);
      }
    }
  }
  sh_free_expansion(texp,2);
  /* r^3 int, MPa to Pa, traction on the plate base is -sigma_rh,
     4 pi from the normalization of the harmonics */
  fac = -pow(pl->rtrac*hc->re,3.0)*1.0e6*4.0*HC_PI;
  for(c=0;c < 3*pl->np;c++){
    u = pl->ucoef + c*2*pl->ncoef;
    sum = 0.0;
    for(q=0;q < 2*pl->ncoef;q++)
      sum += tc[q]*u[q];
    tq[c] = fac*sum;
  }
  free(tc);
}
/*

  driving torques and interaction matrix

*/
void hc_plates_torques(struct hcs *hc, struct hc_parameters *p, struct hc_plates *pl)
{
  struct sh_lms *dzero = NULL,*sol = NULL,*pzero = NULL;
  int n3,c,nsol;

  n3 = 3*pl->np;
  pl->rtrac = 1.0 - pl->ztrac/HC_RE_KM;
  if(pl->rtrac <= hc->r[0])
    HC_ERROR("hc_plates_torques","traction depth below the CMB");
  pl->tdrive = (double *)malloc(sizeof(double)*n3);
  pl->pmat = (double *)malloc(sizeof(double)*n3*n3);
  if((!pl->tdrive)||(!pl->pmat))
    HC_MEMERROR("hc_plates_torques");
  nsol = hc->nradp2*3;
  sh_allocate_and_init(&sol,nsol,pl->lmax,hc->sh_type,HC_VECTOR,FALSE,FALSE);
  sh_allocate_and_init(&pzero,2,pl->lmax,hc->sh_type,1,FALSE,FALSE);
  sh_allocate_and_init(&dzero,hc->inho,hc->dens_anom[0].lmax,hc->sh_type,0,FALSE,FALSE);
  /* driving torques: density anomalies, fixed surface */
  hc_solve(hc,FALSE,HC_RTRACTIONS,sol,TRUE,TRUE,TRUE,FALSE,FALSE,
	   pzero,hc->dens_anom,NULL,FALSE);
  hc_plates_torques_of_solution(hc,pl,pl->tdrive);
  if(p->verbose)
    fprintf(stderr,"hc_plates_torques: driving torques done, now %i unit rotations\n",n3);
  /* interaction matrix: unit rotations, no density anomalies */
  for(c=0;c < n3;c++){
    hc_solve(hc,FALSE,HC_RTRACTIONS,sol,TRUE,TRUE,TRUE,FALSE,FALSE,
	     (pl->upvel+2*c),dzero,NULL,FALSE);
    hc_plates_torques_of_solution(hc,pl,(pl->pmat+c*n3));
  }
  if(p->verbose)
    fprintf(stderr,"hc_plates_torques: interaction matrix done, tractions at %g km depth\n",
	    pl->ztrac);
  sh_free_expansion(sol,nsol);
  sh_free_expansion(pzero,2);
  sh_free_expansion(dzero,hc->inho);
}
/*

  solve P w = - T_d by SVD, remove the net rotation

*/
void hc_plates_solve(struct hc_plates *pl, hc_boolean verbose)
{
  int n3,i,j,c;
  double *b,qsum[9],qinv[9],qw[3],wnr[3],*q;

  n3 = 3*pl->np;
  b = (double *)malloc(sizeof(double)*n3);
  pl->omega = (double *)malloc(sizeof(double)*n3);
  pl->sval = (double *)malloc(sizeof(double)*n3);
  if((!b)||(!pl->omega)||(!pl->sval))
    HC_MEMERROR("hc_plates_solve");
  for(i=0;i < n3;i++)
    b[i] = -pl->tdrive[i];
  pl->nsval_used = hc_plates_svd_solve(pl->pmat,n3,b,pl->omega,pl->sval,
				       HC_PLATE_SVD_TOL);
  if(verbose){
    fprintf(stderr,"hc_plates_solve: %i of %i singular values used, largest %.4e, smallest used %.4e\n",
	    pl->nsval_used,n3,pl->sval[0],pl->sval[pl->nsval_used-1]);
    fprintf(stderr,"hc_plates_solve: smallest singular values relative to largest:");
    for(i=n3-4;i < n3;i++)
      if(i >= 0)
	fprintf(stderr," %.2e",pl->sval[i]/pl->sval[0]);
    fprintf(stderr,"\n");
  }
  /* net rotation: w_nr = (sum Q_i)^-1 sum Q_i w_i */
  for(c=0;c < 9;c++)
    qsum[c] = 0.0;
  qw[0] = qw[1] = qw[2] = 0.0;
  for(i=0;i < pl->np;i++){
    q = pl->qmat + 9*i;
    for(c=0;c < 9;c++)
      qsum[c] += q[c];
    for(c=0;c < 3;c++)
      for(j=0;j < 3;j++)
	qw[c] += q[c*3+j]*pl->omega[3*i+j];
  }
  hc_plates_inv3(qsum,qinv);
  for(c=0;c < 3;c++){
    wnr[c] = 0.0;
    for(j=0;j < 3;j++)
      wnr[c] += qinv[c*3+j]*qw[j];
  }
  for(i=0;i < pl->np;i++)
    for(c=0;c < 3;c++)
      pl->omega[3*i+c] -= wnr[c];
  if(verbose)
    fprintf(stderr,"hc_plates_solve: removed net rotation %.3e deg/Myr\n",
	    sqrt(wnr[0]*wnr[0]+wnr[1]*wnr[1]+wnr[2]*wnr[2]));
  free(b);
}
/*

  best fit Euler vectors of the plate velocities given with -pvel
  (pvel, internal convention): minimize int_plate |v - w x r|^2 dA,
  i.e. Q_i w_i = int_plate r x v dA. The components of the right hand
  side are int v . v_ik dOmega with the unit rotation fields v_ik, i.e.
  sums over the products of the vector harmonic coefficients, exact for
  velocities band limited to the lmax of the solution (which -pvel sets)

*/
void hc_plates_observed(struct hcs *hc, struct hc_plates *pl,
			struct sh_lms *pvel, hc_boolean verbose)
{
  int ip,c,j,cs,l,m,jidx,q;
  double *rhs,qinv[9],*vc,*u,sum;
  HC_CPREC value[2];

  vc = (double *)calloc(2*pl->ncoef,sizeof(double));
  rhs = (double *)malloc(sizeof(double)*3*pl->np);
  pl->omega_obs = (double *)malloc(sizeof(double)*3*pl->np);
  if((!vc)||(!rhs)||(!pl->omega_obs))
    HC_MEMERROR("hc_plates_observed");
  if(pvel[0].lmax > pl->lmax)
    HC_ERROR("hc_plates_observed","velocities have higher lmax than the solution");
  /* coefficients with the vector harmonic normalization */
  for(cs=0;cs < 2;cs++){
    for(l=1;l <= pvel[0].lmax;l++){
      for(m=0;m <= l;m++){
	jidx = l*(l+1)/2 + m;
	sh_get_coeff((pvel+cs),l,m,2,FALSE,value);
	vc[cs*pl->ncoef+2*jidx] = value[0]*(double)hc->lfac[l];
	vc[cs*pl->ncoef+2*jidx+1] = (m == 0)?(0.0):(value[1]*(double)hc->lfac[l]);
      }
    }
  }
  for(c=0;c < 3*pl->np;c++){
    u = pl->ucoef + c*2*pl->ncoef;
    sum = 0.0;
    for(q=0;q < 2*pl->ncoef;q++)
      sum += vc[q]*u[q];
    rhs[c] = 4.0*HC_PI*sum;
  }
  for(ip=0;ip < pl->np;ip++){
    hc_plates_inv3((pl->qmat+9*ip),qinv);
    for(c=0;c < 3;c++){
      pl->omega_obs[3*ip+c] = 0.0;
      for(j=0;j < 3;j++)
	pl->omega_obs[3*ip+c] += qinv[c*3+j]*rhs[3*ip+j];
    }
  }
  pl->obs_mask = (int *)malloc(sizeof(int)*pl->np);
  if(!pl->obs_mask)
    HC_MEMERROR("hc_plates_observed");
  for(ip=0;ip < pl->np;ip++)
    pl->obs_mask[ip] = 1;
  pl->obs_nnr = FALSE;		/* the fit is to the -pvel field as given */
  snprintf(pl->obs_source,HC_CHAR_LENGTH,"best fit Euler vectors of the -pvel velocities");
  pl->have_obs = TRUE;
  free(vc);
  free(rhs);
  if(verbose)
    fprintf(stderr,"hc_plates_observed: best fit Euler vectors of the -pvel velocities computed\n");
}
/*

  observed Euler vectors from a file (-pobs): lines with a plate code and
  wx wy wz [deg/Myr]; lines starting with # and lines that do not have
  this form are skipped. Codes are matched exactly (case sensitive) to
  the plate codes of the geometry, after any merging (a merged plate
  takes the code of the plate it was merged into).

  If every plate of the geometry has an observed vector, their net
  rotation over this geometry,

  w_net = (sum_i Q_i)^-1 sum_i Q_i w_i,  Q_i = int_plate_i (I - r r^T) dA,

  is removed, which puts them into the no net rotation frame of the
  geometry (Solomon & Sleep, 1974; Argus & Gordon, 1991), the frame of
  the predicted Euler vectors. Vectors given relative to a fixed plate
  (e.g. NUVEL-1A relative to the Pacific) are thereby converted; for a
  set that is already in a no net rotation frame defined with a
  different geometry (e.g. NNR-MORVEL56 with the PB2002 plates), the
  correction is small and makes the frames consistent. If some plates
  have no observed vector, the frame is left as given and only those
  plates with vectors are compared.

*/
void hc_plates_read_obs(struct hc_plates *pl, char *filename,
			hc_boolean verbose)
{
  FILE *in;
  char line[HC_CHAR_LENGTH],code[HC_CHAR_LENGTH];
  double w[3],qs[9],qi[9],t[3],*q;
  int ip,i,j,nfound,nunused,found;

  pl->omega_obs = (double *)calloc(3*pl->np,sizeof(double));
  pl->obs_mask = (int *)calloc(pl->np,sizeof(int));
  if((!pl->omega_obs)||(!pl->obs_mask))
    HC_MEMERROR("hc_plates_read_obs");
  in = hc_fopen(filename,"r","hc_plates_read_obs","hc");
  nunused = 0;
  while(fgets(line,HC_CHAR_LENGTH,in)){
    if((line[0] == '#')||(sscanf(line,"%s %lf %lf %lf",code,w,(w+1),(w+2)) != 4))
      continue;
    found = 0;
    for(ip=0;ip < pl->np;ip++){
      if(strcmp(pl->code[ip],code) == 0){
	if(pl->obs_mask[ip])
	  fprintf(stderr,"hc_plates_read_obs: %s: %s given twice, using the last\n",
		  filename,code);
	for(i=0;i < 3;i++)
	  pl->omega_obs[3*ip+i] = w[i];
	pl->obs_mask[ip] = 1;
	found = 1;
      }
    }
    if(!found){
      nunused++;
      if(verbose)
	fprintf(stderr,"hc_plates_read_obs: %s: plate %s is not in the geometry\n",
		filename,code);
    }
  }
  fclose(in);
  for(ip=nfound=0;ip < pl->np;ip++){
    if(pl->obs_mask[ip])
      nfound++;
    else
      fprintf(stderr,"hc_plates_read_obs: %s: no Euler vector for plate %s\n",
	      filename,pl->code[ip]);
  }
  if(!nfound)
    HC_ERROR("hc_plates_read_obs","no observed Euler vector matches a plate code");
  snprintf(pl->obs_source,HC_CHAR_LENGTH,"%s",filename);
  pl->have_obs = TRUE;
  pl->obs_nnr = FALSE;
  pl->obs_netrot[0] = pl->obs_netrot[1] = pl->obs_netrot[2] = 0.0;
  if(nfound == pl->np){
    /* remove the net rotation over this geometry */
    for(i=0;i < 9;i++)
      qs[i] = 0.0;
    t[0] = t[1] = t[2] = 0.0;
    for(ip=0;ip < pl->np;ip++){
      q = pl->qmat + 9*ip;
      for(i=0;i < 9;i++)
	qs[i] += q[i];
      for(i=0;i < 3;i++)
	for(j=0;j < 3;j++)
	  t[i] += q[i*3+j]*pl->omega_obs[3*ip+j];
    }
    hc_plates_inv3(qs,qi);
    for(i=0;i < 3;i++)
      for(j=0;j < 3;j++)
	pl->obs_netrot[i] += qi[i*3+j]*t[j];
    for(ip=0;ip < pl->np;ip++)
      for(i=0;i < 3;i++)
	pl->omega_obs[3*ip+i] -= pl->obs_netrot[i];
    pl->obs_nnr = TRUE;
  }else{
    fprintf(stderr,"hc_plates_read_obs: %i of %i plates without observed Euler vector, the net rotation\n",
	    pl->np-nfound,pl->np);
    fprintf(stderr,"hc_plates_read_obs: of the observed vectors is not removed; compare frames with care\n");
  }
  if(verbose){
    fprintf(stderr,"hc_plates_read_obs: %i of %i plates with observed Euler vectors from %s, %i entries not used\n",
	    nfound,pl->np,filename,nunused);
    if(pl->obs_nnr)
      fprintf(stderr,"hc_plates_read_obs: removed net rotation %.6f %.6f %.6f deg/Myr (%.6f deg/Myr)\n",
	      pl->obs_netrot[0],pl->obs_netrot[1],pl->obs_netrot[2],
	      sqrt(pl->obs_netrot[0]*pl->obs_netrot[0]+pl->obs_netrot[1]*pl->obs_netrot[1]+
		   pl->obs_netrot[2]*pl->obs_netrot[2]));
  }
}
/*

  fit measures of the predicted to the observed Euler vectors, over the
  plates with observed vectors and an area of at least fit_amin (-pfmin;
  smaller plates remain part of the torque balance and of the net
  rotation, but are not compared, e.g. to compare a geometry with many
  microplates such as PB2002 to observations for the larger plates)

  Following Becker & O'Connell (2001), eq. (4): the correlation, r, of
  the Cartesian components of the Euler vectors, and the variance
  reduction VR = 1 - sum |w_obs - w_mod|^2 / sum |w_obs|^2, and the same
  with each plate weighted by its area (rw, VRw).

  For rigid plates, int |v|^2 dA = sum_i w_i^T Q_i w_i, so the same
  measures for the surface velocity fields follow exactly from the plate
  matrices Q_i (rv, VRv), as do the rms velocities. Becker & O'Connell
  (2001) note that rw approximates the point by point correlation of the
  velocities; rv is that correlation.

*/
void hc_plates_fit(struct hcs *hc, struct hc_plates *pl,
		   struct hc_plate_fit *f)
{
  int i,c,j;
  double w,sab,saa,sbb,swab,swaa,swbb,d2,swd2,a,b,qab,qaa,qbb,qdd,
    asum,*q,*wo,*wm,qa[3],qb[3],dd[3];

  sab = saa = sbb = swab = swaa = swbb = d2 = swd2 = 0.0;
  qab = qaa = qbb = qdd = asum = 0.0;
  f->nobs = 0;
  for(i=0;i < pl->np;i++){
    if((!pl->obs_mask[i])||(pl->area[i] < pl->fit_amin))
      continue;
    f->nobs++;
    w = pl->area[i];
    wo = pl->omega_obs + 3*i;
    wm = pl->omega + 3*i;
    for(c=0;c < 3;c++){
      a = wo[c];
      b = wm[c];
      sab += a*b;
      saa += a*a;
      sbb += b*b;
      swab += w*a*b;
      swaa += w*a*a;
      swbb += w*b*b;
      d2 += (a-b)*(a-b);
      swd2 += w*(a-b)*(a-b);
    }
    q = pl->qmat + 9*i;
    for(c=0;c < 3;c++){
      qa[c] = qb[c] = dd[c] = 0.0;
      for(j=0;j < 3;j++){
	qa[c] += q[c*3+j]*wo[j];
	qb[c] += q[c*3+j]*wm[j];
      }
    }
    for(c=0;c < 3;c++){
      qab += wo[c]*qb[c];
      qaa += wo[c]*qa[c];
      qbb += wm[c]*qb[c];
      dd[c] = wo[c]-wm[c];
    }
    for(c=0;c < 3;c++)
      for(j=0;j < 3;j++)
	qdd += dd[c]*q[c*3+j]*dd[j];
    asum += 0.5*(q[0]+q[4]+q[8]);	/* trace Q_i = 2 A_i */
  }
  if(!f->nobs){
    fprintf(stderr,"hc_plates_fit: no plate with an observed vector is larger than %g sr\n",
	    pl->fit_amin);
    f->r = f->rw = f->vr = f->vrw = f->rv = f->vrv = f->vrms_mod = f->vrms_obs = 0.0;
    return;
  }
  f->r = sab/sqrt(saa*sbb);
  f->rw = swab/sqrt(swaa*swbb);
  f->vr = 1.0 - d2/saa;
  f->vrw = 1.0 - swd2/swaa;
  f->rv = qab/sqrt(qaa*qbb);
  f->vrv = 1.0 - qdd/qaa;
  f->vrms_mod = sqrt(qbb/asum)*hc->vel_scale;
  f->vrms_obs = sqrt(qaa/asum)*hc->vel_scale;
}
/*

  Euler pole longitude, latitude [deg] and rate [deg/Myr]

*/
void hc_plates_pole(double *w, double *lon, double *lat, double *rate)
{
  *rate = sqrt(w[0]*w[0]+w[1]*w[1]+w[2]*w[2]);
  if(*rate > 0.0){
    *lat = asin(w[2]/(*rate))/PIOVERONEEIGHTY;
    *lon = fmod(atan2(w[1],w[0])/PIOVERONEEIGHTY+360.0,360.0);
  }else{
    *lat = *lon = 0.0;
  }
}
/*

  write the results: Euler vectors, fit, driving torques, interaction
  matrix, plate velocities and plate ids on a regular grid, and the
  plate boundaries as used

*/
void hc_plates_output(struct hcs *hc, struct hc_plates *pl, hc_boolean verbose)
{
  FILE *out;
  int i,j,k,ip,n3;
  double lon,lat,rate,x[3],v[3],vo[3],eth[3],eph[3],ve,vn,veo,vno,nr;
  struct hc_plate_fit f;

  n3 = 3*pl->np;
  if(pl->have_obs)
    hc_plates_fit(hc,pl,&f);
  /* Euler vectors */
  out = hc_fopen(HC_PLATES_EULER_FILE,"w","hc_plates_output","hc");
  fprintf(out,"# Euler vectors from the torque balance (hc -plates), no net rotation frame\n");
  fprintf(out,"# tractions at %g km depth, lmax %i, %i of %i singular values used\n",
	  pl->ztrac,pl->lmax,pl->nsval_used,n3);
  if(pl->have_obs){
    fprintf(out,"# observed: %s%s\n",pl->obs_source,
	    (pl->obs_nnr)?(", net rotation over this geometry removed"):(""));
    fprintf(out,"# fit (see %s) over %i plates%s: r = %.4f rw = %.4f VR = %.4f VRw = %.4f rv = %.4f VRv = %.4f\n",
	    HC_PLATES_FIT_FILE,f.nobs,(pl->fit_amin > 0)?(" (-pfmin)"):(""),f.r,f.rw,f.vr,f.vrw,f.rv,f.vrv);
  }
  fprintf(out,"# code area[sr] wx wy wz [deg/Myr] lon lat rate [deg, deg/Myr]%s\n",
	  (pl->have_obs)?(" wx_obs wy_obs wz_obs [deg/Myr, NaN if not given]"):(""));
  for(ip=0;ip < pl->np;ip++){
    hc_plates_pole((pl->omega+3*ip),&lon,&lat,&rate);
    fprintf(out,"%-6s %10.6f %13.8f %13.8f %13.8f %9.3f %8.3f %11.8f",
	    pl->code[ip],pl->area[ip],pl->omega[3*ip],pl->omega[3*ip+1],
	    pl->omega[3*ip+2],lon,lat,rate);
    if(pl->have_obs){
      if(pl->obs_mask[ip])
	fprintf(out," %13.8f %13.8f %13.8f",pl->omega_obs[3*ip],
		pl->omega_obs[3*ip+1],pl->omega_obs[3*ip+2]);
      else
	fprintf(out," %13s %13s %13s","NaN","NaN","NaN");
    }
    fprintf(out,"\n");
  }
  fclose(out);
  /* fit */
  if(pl->have_obs){
    out = hc_fopen(HC_PLATES_FIT_FILE,"w","hc_plates_output","hc");
    fprintf(out,"# fit of the predicted (hc -plates) to the observed Euler vectors\n");
    fprintf(out,"# observed: %s\n",pl->obs_source);
    if(pl->obs_nnr){
      nr = sqrt(pl->obs_netrot[0]*pl->obs_netrot[0]+pl->obs_netrot[1]*pl->obs_netrot[1]+
		pl->obs_netrot[2]*pl->obs_netrot[2]);
      fprintf(out,"# net rotation of the observed vectors over this geometry, removed: %.6f %.6f %.6f deg/Myr (%.6f deg/Myr)\n",
	      pl->obs_netrot[0],pl->obs_netrot[1],pl->obs_netrot[2],nr);
    }else
      fprintf(out,"# net rotation of the observed vectors not removed\n");
    fprintf(out,"# r, VR: correlation and variance reduction of the Euler vectors; rw, VRw: plate area\n");
    fprintf(out,"# weighted (Becker & O'Connell, 2001); rv, VRv: the same for the surface velocity fields;\n");
    fprintf(out,"# vrms_mod, vrms_obs: rms velocities [cm/yr], all over the nobs plates with observed vectors\n");
    if(pl->fit_amin > 0)
      fprintf(out,"# plates smaller than %g sr are not used in the fit (-pfmin)\n",pl->fit_amin);
    fprintf(out,"# nobs nplates r rw VR VRw rv VRv vrms_mod vrms_obs\n");
    fprintf(out,"%i %i %.4f %.4f %.4f %.4f %.4f %.4f %.4f %.4f\n",f.nobs,pl->np,
	    f.r,f.rw,f.vr,f.vrw,f.rv,f.vrv,f.vrms_mod,f.vrms_obs);
    fclose(out);
    fprintf(stderr,"hc_plates_output: fit to %s (%i of %i plates): r = %.4f rw = %.4f VR = %.1f%% VRw = %.1f%%\n",
	    pl->obs_source,f.nobs,pl->np,f.r,f.rw,f.vr*100,f.vrw*100);
    fprintf(stderr,"hc_plates_output: velocities: rv = %.4f VRv = %.1f%%, rms predicted %.2f, observed %.2f cm/yr\n",
	    f.rv,f.vrv*100,f.vrms_mod,f.vrms_obs);
  }
  /* driving torques */
  out = hc_fopen(HC_PLATES_TORQUE_FILE,"w","hc_plates_output","hc");
  fprintf(out,"# driving torques of the density anomalies [N m]: code Tx Ty Tz\n");
  for(ip=0;ip < pl->np;ip++)
    fprintf(out,"%-6s %14.6e %14.6e %14.6e\n",pl->code[ip],pl->tdrive[3*ip],
	    pl->tdrive[3*ip+1],pl->tdrive[3*ip+2]);
  fclose(out);
  /* interaction matrix */
  out = hc_fopen(HC_PLATES_PMAT_FILE,"w","hc_plates_output","hc");
  fprintf(out,"# interaction matrix [N m per deg/Myr], %i x %i, row i = 3*plate+component\n",
	  n3,n3);
  for(i=0;i < n3;i++){
    for(j=0;j < n3;j++)
      fprintf(out," %14.6e",pl->pmat[j*n3+i]);
    fprintf(out,"\n");
  }
  fclose(out);
  /* plate velocities and plate ids on the regular grid */
  out = hc_fopen(HC_PLATES_VEL_FILE,"w","hc_plates_output","hc");
  fprintf(out,"# plate velocities (hc -plates) at the centers of the cells of a %g deg grid\n",pl->dx);
  fprintf(out,"# lon lat id ve vn [deg, cm/yr]%s, id: row in %s\n",
	  (pl->have_obs)?(" ve_obs vn_obs [cm/yr, NaN if not given]"):(""),
	  HC_PLATES_EULER_FILE);
  for(i=0;i < pl->nrlat;i++){
    lat = -90.0 + (i+0.5)*pl->dx;
    for(j=0;j < pl->nrlon;j++){
      lon = (j+0.5)*pl->dx;
      k = i*pl->nrlon+j;
      ip = pl->rid[k];
      hc_plates_lonlat2x(lon,lat,x);
      hc_plates_local_basis(x,eth,eph);
      if(ip >= 0)
	hc_plates_cross((pl->omega+3*ip),x,v);
      else
	v[0] = v[1] = v[2] = 0.0;
      ve = (v[0]*eph[0]+v[1]*eph[1]+v[2]*eph[2])*hc->vel_scale;
      vn = -(v[0]*eth[0]+v[1]*eth[1]+v[2]*eth[2])*hc->vel_scale;
      fprintf(out,"%g %g %i %.5e %.5e",lon,lat,ip+1,ve,vn);
      if(pl->have_obs){
	if((ip >= 0)&&(pl->obs_mask[ip])){
	  hc_plates_cross((pl->omega_obs+3*ip),x,vo);
	  veo = (vo[0]*eph[0]+vo[1]*eph[1]+vo[2]*eph[2])*hc->vel_scale;
	  vno = -(vo[0]*eth[0]+vo[1]*eth[1]+vo[2]*eth[2])*hc->vel_scale;
	  fprintf(out," %.5e %.5e",veo,vno);
	}else
	  fprintf(out," NaN NaN");
      }
      fprintf(out,"\n");
    }
  }
  fclose(out);
  out = hc_fopen(HC_PLATES_ID_FILE,"w","hc_plates_output","hc");
  fprintf(out,"# plate ids as assigned by hc -plates, at the centers of the cells of a %g deg grid\n",pl->dx);
  fprintf(out,"# (grid registration pixel, -R0/360/-90/90 -I%g in GMT), id = row in %s, 0: no plate\n",
	  pl->dx,HC_PLATES_EULER_FILE);
  fprintf(out,"# plates: id code area[sr] lon lat (a point inside the plate near its centroid)\n");
  for(ip=0;ip < pl->np;ip++){
    hc_plates_x2lonlat((pl->lpos+3*ip),&lon,&lat);
    fprintf(out,"# %3i %-6s %10.6f %9.3f %8.3f\n",ip+1,pl->code[ip],pl->area[ip],lon,lat);
  }
  fprintf(out,"# lon lat id\n");
  for(i=0;i < pl->nrlat;i++){
    lat = -90.0 + (i+0.5)*pl->dx;
    for(j=0;j < pl->nrlon;j++)
      fprintf(out,"%g %g %i\n",(j+0.5)*pl->dx,lat,pl->rid[i*pl->nrlon+j]+1);
  }
  fclose(out);
  hc_plates_write_boundaries(pl,HC_PLATES_BOUNDARY_FILE);
  if(verbose)
    fprintf(stderr,"hc_plates_output: written %s, %s, %s, %s, %s, %s%s%s\n",HC_PLATES_EULER_FILE,
	    HC_PLATES_TORQUE_FILE,HC_PLATES_PMAT_FILE,HC_PLATES_VEL_FILE,HC_PLATES_ID_FILE,
	    HC_PLATES_BOUNDARY_FILE,(pl->have_obs)?(", "):(""),
	    (pl->have_obs)?(HC_PLATES_FIT_FILE):(""));
}
/*

  predicted plate velocities as poloidal/toroidal expansion (internal
  convention, as hc plate velocities), written in the -pvel format

*/
void hc_plates_predicted_pvel(struct hcs *hc, struct hc_plates *pl,
			      struct sh_lms *pvel, hc_boolean verbose)
{
  struct sh_lms *tmp = NULL;
  int c,l,m,n3,ic;
  HC_CPREC value[2],sum[2];
  HC_PREC vfac[2];
  FILE *out;

  n3 = 3*pl->np;
  for(ic=0;ic < 2;ic++){
    sh_clear_alm((pvel+ic));
    for(l=0;l <= pl->lmax;l++){
      for(m=0;m <= l;m++){
	sum[0] = sum[1] = 0.0;
	for(c=0;c < n3;c++){
	  sh_get_coeff((pl->upvel+2*c+ic),l,m,2,FALSE,value);
	  sum[0] += pl->omega[c]*value[0];
	  sum[1] += pl->omega[c]*value[1];
	}
	sh_write_coeff((pvel+ic),l,m,(m == 0)?(0):(2),FALSE,sum);
      }
    }
  }
  /* file in the -pvel format: physical convention, cm/yr */
  sh_allocate_and_init(&tmp,2,pl->lmax,hc->sh_type,1,FALSE,FALSE);
  hc_plates_copy_exp((pvel+0),(tmp+0));
  hc_plates_copy_exp((pvel+1),(tmp+1));
  sh_scale_expansion_l_factor((tmp+0),hc->lfac);
  sh_scale_expansion_l_factor((tmp+1),hc->lfac);
  vfac[0] = vfac[1] = hc->vel_scale;
  out = hc_fopen(HC_PLATES_PVEL_FILE,"w","hc_plates_predicted_pvel","hc");
  sh_print_parameters_to_stream(tmp,2,0,1,0.0,out,FALSE,FALSE,FALSE);
  sh_print_coefficients_to_stream(tmp,2,out,vfac,FALSE,FALSE);
  fclose(out);
  sh_free_expansion(tmp,2);
  if(verbose)
    fprintf(stderr,"hc_plates_predicted_pvel: predicted velocities written to %s, used as surface boundary condition\n",
	    HC_PLATES_PVEL_FILE);
}
