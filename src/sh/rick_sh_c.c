#include "hc.h"
/* exponent step of the extended range Legendre recursion, see rick_plmbar1 */
#define RICK_PLM_EXP 480
/*
  synthesis and analysis kernels for the latitudes i0 <= i < i1 of
  the Gauss grid, with the Legendre functions of latitude i at
  plm + i*plm_stride (plm_stride = lmsize for all latitudes stored,
  0 for a buffer holding only the current latitude)
*/
static void rick_shc2d_rows(SH_RICK_PREC *, SH_RICK_PREC *, int, SH_RICK_PREC *,
			    SH_RICK_PREC *, int, SH_RICK_PREC *, SH_RICK_PREC *,
			    struct rick_module *, int, int, int);
static void rick_shd2c_rows(SH_RICK_PREC *, SH_RICK_PREC *, int, SH_RICK_PREC *,
			    SH_RICK_PREC *, int, SH_RICK_PREC *, SH_RICK_PREC *,
			    struct rick_module *, int, int, int, int);

/* //
// compute Legendre function (l,m) evaluated on nlat points
// in latitude and their derviatives with respect to theta, if
// ivec is set to 1
// */

void rick_compute_allplm(int lmax,int ivec,SH_RICK_PREC *plm,
			 SH_RICK_PREC *dplm, struct rick_module *rick)
{
  int i,os;

  if (lmax != rick->nlat-1) {
    fprintf(stderr,"rick_compute_allplm: error: lmax mismatch: nlat/lmax %i %i \n",rick->nlat,lmax);
    /*     print *,nlat,lmax */
    exit(-1);
  }
  os=0;				/* changed this to 0 TWB */
  for (i=0;i < rick->nlat;i++) { /*changed from 1->nlat to 0->nlat-1 - need change in plmbar1 also */
    rick_plmbar1((plm+os),(dplm+os),ivec,lmax,rick->gauss_z[i],rick); /*note change in gauss_z[i] */
    os += rick->lmsize;
  }
}

/* // compute Legendre function (l,m) evaluated on npoints points in
// theta array their derviatives with respect to theta, if ivec is set
// to 1 */

void
rick_compute_allplm_reg (lmax, ivec, plm, dplm, rick, theta, ntheta)
     int lmax;
     int ivec;
     SH_RICK_PREC *plm;
     SH_RICK_PREC *dplm;
     struct rick_module *rick;
     SH_RICK_PREC *theta;
     int ntheta;
{
  int i,os;

  os=0;				/* changed this to 0 TWB */
  for (i=0;i < ntheta;i++) { /*changed from 1->nlat to 0->nlat-1 - need change in plmbar1 also */
    rick_plmbar1((plm+os),(dplm+os),ivec,lmax,cos(theta[i]),rick); /*note change in gauss_z[i] */
    os += rick->lmsize;
  }
}


/* //
// detemine the colatidude and longitude of PIxel index
// where index goes from 0 ... nlon * nlat-1
// */
void
rick_pix2ang (index, lmax, theta, phi, rick)
     int index;
     int lmax;
     SH_RICK_PREC *theta;
     SH_RICK_PREC *phi;
     struct rick_module *rick; {
       int  i,j;
       if(!rick->initialized){
	 fprintf(stderr,"rick_pix2ang: error: rick module not initialized\n");
	 exit(-1);
       }

       j = index;
       i=0;
       while(j > rick->nlonm1) { /* */
	 j -= rick->nlon;
	 i++;
       }
       *theta = rick->gauss_theta[i];
       *phi = rick->dphi * (SH_RICK_PREC)(j);
     }


void
rick_shc2d (cslm, dslm, lmax, ivec, rdatax, rdatay, rick)
     SH_RICK_PREC *cslm;
     SH_RICK_PREC *dslm;
     int lmax;
     int ivec;
     SH_RICK_PREC *rdatax;
     SH_RICK_PREC *rdatay;
     struct rick_module *rick;
{
  //
  // Transforms spherical harmonic coefficients of a scalar (ivec = 0)
  // or a vector (ivec=1) field
  // to data points on a grid. Reverse transform of subroutine
  // shd2c.f so long as the same degree is used and the points
  // in latitude are Gaussian integration points. Maximum degree
  // must be 2**n-1 in order for the FFT to work; this determines
  // the grid spacing in longitude. nlat = lmax+1, nlon = 2*nlat
  //
  // INPUT:
  //
  //		lmax	spherical harmonic degree used in expansion
  //		cslm	(lmsize2) spherical harmonic coefficients
  //             dslm    (lmsize2)
  //                     if ivec, will hold poloidal and toroidal coeff,else
  //                     dslm will not be referenced
  //
  //             ivec   0: scalar 1: vector field
  // OUTPUT:
  //		rdatax	(nlon * nlat) values on grid points
  //             rdatay  (nlon * nlat). x and y will be theta and phi for
  //                     ivec = 1, else rdatay will not be referenced
  //
  // if Ivec is set, assume velocities to be expanded instead
  //
  // input: lmax,ivec
  // local
  SH_RICK_PREC *plm,*dplm;
  int i;
  if(!rick->initialized){
    fprintf(stderr,"rick_shc2d: error: initialize first\n");
    exit(-1);
  }
  if(lmax != rick->nlat-1){
    fprintf(stderr,"rick_shc2d: error: lmax mismatch: nlat: %i lmax: %i\n",
	    rick->nlat,lmax);
    exit(-1);
  }
  /*
    Legendre functions for one latitude at a time, so that the memory
    needed scales with lmax^2 rather than lmax^3 (12/2026)
  */
  rick_vecalloc(&plm,rick->lmsize,"rick_shc2d: mem 1");
  if(ivec)
    rick_vecalloc(&dplm,rick->lmsize,"rick_shc2d: mem 2");
  else
    dplm = plm;
  for(i=0;i < rick->nlat;i++){
    rick_plmbar1(plm,dplm,ivec,lmax,rick->gauss_z[i],rick);
    rick_shc2d_rows(cslm,dslm,lmax,plm,dplm,ivec,rdatax,rdatay,rick,i,i+1,0);
  }
  free(plm);
  if(ivec)
    free(dplm);
}
/*

   converts on regular basis with locations cos(theta)[], phi[]  long

*/
void
rick_shc2d_reg (cslm, dslm, lmax, ivec, rdatax, rdatay, rick, theta, ntheta, phi, nphi, save_sincos_fac)
     SH_RICK_PREC *cslm;
     SH_RICK_PREC *dslm;
     int lmax;
     int ivec;
     SH_RICK_PREC *rdatax;
     SH_RICK_PREC *rdatay;
     struct rick_module *rick;
     SH_RICK_PREC *theta;
     int ntheta;
     SH_RICK_PREC *phi;
     int nphi;
     hc_boolean save_sincos_fac;
{
  SH_RICK_PREC *plm,*dplm;
  int i;
  if(!rick->initialized){
    fprintf(stderr,"rick_shc2d_reg: error: initialize first\n");
    exit(-1);
  }
  /*
    Legendre functions for one latitude at a time, so that the memory
    needed scales with lmax^2 rather than lmax^3 (12/2026); the sin/cos
    factors of the longitudes are computed once
  */
  rick_vecalloc(&plm,rick->lmsize,"rick_shc2d_reg: mem 1");
  if(ivec)
    rick_vecalloc(&dplm,rick->lmsize,"rick_shc2d_reg: mem 2");
  else
    dplm = plm;
  if(!save_sincos_fac)
    rick->sin_cos_saved = FALSE;	/* compute them for these phi */
  for(i=0;i < ntheta;i++){
    rick_plmbar1(plm,dplm,ivec,lmax,cos(theta[i]),rick);
    rick_shc2d_pre_reg(cslm,dslm,lmax,plm,dplm,ivec,(rdatax+i*nphi),
		       (ivec)?(rdatay+i*nphi):(rdatay),rick,(theta+i),1,
		       phi,nphi,1);
  }
  if(!save_sincos_fac)
    rick->sin_cos_saved = FALSE; /* do not keep them for other phi */
  free(plm);
  if(ivec)
    free(dplm);
}



/* //
// the actual routine to go from spectral to spatial: added structure rick
// */
void
rick_shc2d_pre (cslm, dslm, lmax, plm, dplm, ivec, rdatax, rdatay, rick)
     SH_RICK_PREC *cslm;
     SH_RICK_PREC *dslm;
     int lmax;
     SH_RICK_PREC *plm;
     SH_RICK_PREC *dplm;
     int ivec;
     SH_RICK_PREC *rdatax;
     SH_RICK_PREC *rdatay;
     struct rick_module *rick;
{
  /* all latitudes, with the Legendre functions of all latitudes in plm */
  rick_shc2d_rows(cslm,dslm,lmax,plm,dplm,ivec,rdatax,rdatay,rick,
		  0,rick->nlat,rick->lmsize);
}
/*
  synthesis kernel for latitude i of the Gauss grid, scalar field:
  sums over l for each m with the Legendre functions at plm + oplm,
  inverse FFT into rdatax[ios1 ...]; valuex is work space of nlon+2
*/
static void rick_shc2d_lat_scalar(SH_RICK_PREC *cslm, SH_RICK_PREC *plm, int oplm,
				  int ios1, SH_RICK_PREC *valuex, SH_RICK_PREC *rdatax,
				  struct rick_module *rick)
{
  static int negunity = -1;	/* an actual constant */
  int j,j2,l,m,m2,nlon2;

  nlon2 = rick->nlon + 2;
  /*
     scalar
  */
  for(j=0;j < nlon2;j++)
    valuex[j] = 0.0;               /* init with 0.0es */
  l = 0;
  m = -1;
  for (j=j2=0; j < rick->lmsize; j++,j2+=2) { /* loop through l,m */
    m++;
    if (m > l) {
      m=0;
      l++;
    }
    m2 = 2*m;
    //fprintf(stderr,"%11i %11i %11g %11g\n",l,m,cslm[j2],cslm[j2+1]);
    /*  add up contributions from all l,m  */
    valuex[m2]   +=  /* cos term */
      plm[oplm+j] * (SH_RICK_PREC)cslm[j2]; /* A coeff */
    valuex[m2+1] +=  /* sin term */
      plm[oplm+j] * (SH_RICK_PREC)cslm[j2+1];   /* B coeff */
  }

  /* compute inverse FFT  */
#ifdef NO_RICK_FORTRAN
  rick_cs2ab(valuex,rick->nlon);
  rick_realft_nr((valuex-1),rick->nlat,negunity);
#else
  rick_f90_cs2ab(valuex,&rick->nlon);
  rick_f90_realft(valuex,&rick->nlat,&negunity);
#endif

  for (j=0; j < rick->nlon; j++) { /* can't vectorize */
    rdatax[ios1 + j] = valuex[j]/(SH_RICK_PREC)(rick->nlat);
  }
}
/*
  synthesis kernel for latitude i of the Gauss grid, vector field
  (poloidal cslm, toroidal dslm) into rdatax (theta) and rdatay (phi)
  components; valuex, valuey are work space of nlon+2
*/
static void rick_shc2d_lat_vector(SH_RICK_PREC *cslm, SH_RICK_PREC *dslm,
				  SH_RICK_PREC *plm, SH_RICK_PREC *dplm, int oplm,
				  int ios1, int i, SH_RICK_PREC *valuex,
				  SH_RICK_PREC *valuey, SH_RICK_PREC *rdatax,
				  SH_RICK_PREC *rdatay, struct rick_module *rick)
{
  static int negunity = -1;	/* an actual constant */
  SH_RICK_PREC dpdt,dpdp;
  int j,j2,l,m,m2,lm1,nlon2;

  nlon2 = rick->nlon + 2;
  /*
     vector harmonics
  */
  for(j=0;j < nlon2;j++){
    valuex[j] = valuey[j] = 0.0;
  }
  l = 1;
  m = -1;
  /* start at l = 1 */
  for (j=1,j2=2; j < rick->lmsize; j++,j2+=2) {
    /* loop through l,m */
    m++;
    if (m > l) {
      m=0;
      l++;
    }
    m2  = 2*m;
    /* derivative factors */
    lm1 = l - 1;
    dpdt = dplm[oplm+j] * (SH_RICK_PREC)rick->ell_factor[lm1]; /* d_theta(P_lm) factor */
    dpdp  = ((SH_RICK_PREC)m) * plm[oplm+j]/ (SH_RICK_PREC)rick->sin_theta[i];
    dpdp *= (SH_RICK_PREC)rick->ell_factor[lm1]; /* d_phi (P_lm) factor */
    /* add up contributions from all l,m

       u_theta

    */
    valuex[m2] +=   /* cos term */
      cslm[j2]   * dpdt + dslm[j2+1] * dpdp;
    valuex[m2+1] +=   /* sin term */
      cslm[j2+1] * dpdt - dslm[j2]   * dpdp;
    /*
       u_phi
    */
    valuey[m2] +=  // cos term
      cslm[j2+1] * dpdp  - dslm[j2]   * dpdt;
    valuey[m2+1] +=   // sin term
      - cslm[j2] * dpdp  - dslm[j2+1] * dpdt;
  }	/* end l,m loop */
  /* do inverse FFTs */
#ifdef NO_RICK_FORTRAN
  rick_cs2ab(valuex,rick->nlon);
  rick_cs2ab(valuey,rick->nlon);
  rick_realft_nr((valuex-1),rick->nlat,negunity);
  rick_realft_nr((valuey-1),rick->nlat,negunity);
#else
  rick_f90_cs2ab(valuex,&rick->nlon);
  rick_f90_cs2ab(valuey,&rick->nlon);
  rick_f90_realft(valuex,&rick->nlat,&negunity);
  rick_f90_realft(valuey,&rick->nlat,&negunity);
#endif
  /* assign to output array */
  for (j=0; j < rick->nlon; j++) {
    rdatax[ios1 + j] = valuex[j]/(SH_RICK_PREC)(rick->nlat);
    rdatay[ios1 + j] = valuey[j]/(SH_RICK_PREC)(rick->nlat);
  }
}
static void rick_shc2d_rows (cslm, dslm, lmax, plm, dplm, ivec, rdatax, rdatay, rick, i0, i1, plm_stride)
     SH_RICK_PREC *cslm;
     SH_RICK_PREC *dslm;
     int lmax;
     SH_RICK_PREC *plm;
     SH_RICK_PREC *dplm;
     int ivec;
     SH_RICK_PREC *rdatax;
     SH_RICK_PREC *rdatay;
     struct rick_module *rick;
     int i0;
     int i1;
     int plm_stride;
{
  /* //
  // Legendre functions are precomputed
  // */
  SH_RICK_PREC  *valuex, *valuey;
  int  i,ios1,lmaxp1,lmaxp1t2,oplm,nlon2;
  if(!rick->initialized){
    fprintf(stderr,"rick_shc2d_pre: error: initialize modules first\n");
    exit(-1);
  }
  // check bounds
  lmaxp1 = lmax + 1;                // this is nlat
  lmaxp1t2 = 2 * lmaxp1;               // this is nlon
  if((rick->nlat != lmaxp1)||(rick->nlon != lmaxp1t2)){
    fprintf(stderr,"rick_shc2d_pre: dimension mismatch: lmax: %i nlon: %i nlat:%i\n",
	    lmax,rick->nlon,rick->nlat);
    exit(-1);
  }
  if(ivec){
    if(!rick->vector_sh_fac_init){
      fprintf(stderr,"rick_shc2d_pre: error: vector harmonics factors not initialized\n");
      exit(-1);
    }
  }
  nlon2 = rick->nlon + 2;
  /* allocate value arrays */
  rick_vecalloc(&valuex,nlon2,"rick_shc2d_pre 1");
  if(ivec)
    rick_vecalloc(&valuey,nlon2,"rick_shc2d_pre 2");

  for (i=i0;i < i1; i++) {
    /*
	loop through latitudes
    */
    oplm = i * plm_stride;        /*  offset for Plm array. (changed indices TWB) */
    ios1 = i * rick->nlon;        /* offset for data array */
    if(!ivec)
      rick_shc2d_lat_scalar(cslm,plm,oplm,ios1,valuex,rdatax,rick);
    else
      rick_shc2d_lat_vector(cslm,dslm,plm,dplm,oplm,ios1,i,valuex,valuey,
			    rdatax,rdatay,rick);
  } /* end latitude loop */

  /* free temporary arrays */
  free(valuex);
  if(ivec)
    free(valuey);

}

/*

   regularly spaced version, data are requested on a ntheta by nphi grid,
   with nphi values in each column, located at phi[], and ntheta values
   in each row at theta[]

*/
/*
  synthesis on the regular grid theta[ntheta] x phi[nphi] of a scalar
  field, by direct summation with the Legendre functions plm (for each
  theta) and the sin/cos factors in rick->sfac, rick->cfac
*/
static void rick_shc2d_reg_scalar(SH_RICK_PREC *cslm, int lmaxp1, SH_RICK_PREC *plm,
				  SH_RICK_PREC *rdatax, struct rick_module *rick,
				  int ntheta, int nphi)
{
  SH_RICK_PREC *loc_plma=NULL,*loc_plmb=NULL;
  int  i,j,k,k2,m,ios1,ios2,ios3,l,idata;

  /*

     scalar

  */
  rick_vecrealloc(&loc_plma,ntheta*rick->lmsize,"rick_shc2d_pre_reg 3");
  rick_vecrealloc(&loc_plmb,ntheta*rick->lmsize,"rick_shc2d_pre_reg 4");
  for(i=ios1=0;i < ntheta;i++){ /* theta dependent array */
    for(k=k2=0;k < rick->lmsize;k++,k2+=2,ios1++){
      loc_plma[ios1] =  cslm[k2  ] * plm[ios1];
      loc_plmb[ios1] =  cslm[k2+1] * plm[ios1];
    }
  }
  for (idata=i=ios2=0;i < ntheta; i++,ios2 += rick->lmsize) { /* theta loop */
    for(ios3=j=0;j < nphi;j++,idata++,ios3 += lmaxp1){ /* phi loop */

      /* m = 0 , l = 0*/
      l=0;
      m=0;
      rdatax[idata] = loc_plma[ios2];
      for (k=1; k < rick->lmsize; k++) {
	m++;
	if (m > l) {
	  m=0;
	  l++;
	}
	rdatax[idata] += loc_plma[ios2+k] * rick->cfac[ios3+m];
	if(m != 0)
	  rdatax[idata] += loc_plmb[ios2+k] * rick->sfac[ios3+m];
      }
    }
  }

  free(loc_plma);
  free(loc_plmb);
}
/*
  synthesis on the regular grid theta[ntheta] x phi[nphi] of a vector
  field (poloidal cslm, toroidal dslm) into the theta (rdatax) and phi
  (rdatay) components, by direct summation
*/
static void rick_shc2d_reg_vector(SH_RICK_PREC *cslm, SH_RICK_PREC *dslm, int lmaxp1,
				  SH_RICK_PREC *plm, SH_RICK_PREC *dplm,
				  SH_RICK_PREC *rdatax, SH_RICK_PREC *rdatay,
				  struct rick_module *rick, SH_RICK_PREC *theta,
				  int ntheta, int nphi)
{
  SH_RICK_HIGH_PREC  dpdt,dpdp,sin_theta;
  int  i,j,k,k2,m,ios2,ios3,l,lm1,idata;

  /*
     vector harmonics
  */
  for (idata=i=ios2=0;i < ntheta; i++,ios2 += rick->lmsize) { /* theta
								 loop */
    sin_theta = sin(theta[i]);
    for(ios3=j=0;j < nphi;j++,idata++,ios3 += lmaxp1){ /* phi loop */


      rdatax[idata] = rdatay[idata] = 0.0;

      l = 0;
      m = 0;
      /* start at l = 1 */
      for (k=1,k2=2; k < rick->lmsize; k++,k2+=2) {
	/* loop through l,m */
	m++;
	if (m > l) {
	  m=0;
	  l++;
	}
	lm1 = l - 1;
	//	  fprintf(stderr,"%5i %5i\t %11g %11g\tPA: %11g  PB: %11g\tTA: %11g TB:%11g\n",
	//	  l,m,rick->ell_factor[lm1],plm[ios2+k],
	//	  SH_RICK_FACTOR(l, m) * cslm[k2] ,SH_RICK_FACTOR(l, m) *cslm[k2+1],
	//	  SH_RICK_FACTOR(l, m) * dslm[k2], SH_RICK_FACTOR(l, m) *dslm[k2+1]);
	dpdt = dplm[ios2+k] * rick->ell_factor[lm1]; /* d_theta(P_lm) factor */
	dpdp  = ((SH_RICK_PREC)m) * plm[ios2+k]/ sin_theta;
	dpdp *= (SH_RICK_PREC)rick->ell_factor[lm1]; /* d_phi (P_lm) factor */

	/*

	   add up contributions from all l,m

	   u_theta

	*/
	rdatax[idata] +=   /* cos term */
	  (cslm[k2]   * dpdt + dslm[k2+1] * dpdp) * rick->cfac[ios3+m];
	rdatax[idata] +=   /* sin term */
	  (cslm[k2+1] * dpdt - dslm[k2]   * dpdp) * rick->sfac[ios3+m];
	/*
	   u_phi
	*/
	rdatay[idata] +=  // cos term
	  (cslm[k2+1] * dpdp  - dslm[k2]   * dpdt) * rick->cfac[ios3+m];
	rdatay[idata] +=   // sin term
	  (- cslm[k2] * dpdp  - dslm[k2+1] * dpdt) * rick->sfac[ios3+m];
      }
      //fprintf(stderr,"%11g %11g %11g %11g\n",theta[j],phi[i],rdatax[i],rdatay[i]);

    }	/* end phi loop */
  } /* end theta loop */
}
void
rick_shc2d_pre_reg (cslm, dslm, lmax, plm, dplm, ivec, rdatax, rdatay, rick, theta, ntheta, phi, nphi, save_sincos_fac)
     SH_RICK_PREC *cslm;
     SH_RICK_PREC *dslm;
     int lmax;
     SH_RICK_PREC *plm;
     SH_RICK_PREC *dplm;
     int ivec;
     SH_RICK_PREC *rdatax;
     SH_RICK_PREC *rdatay;
     struct rick_module *rick;
     SH_RICK_PREC *theta;
     int ntheta;
     SH_RICK_PREC *phi;
     int nphi;
     my_boolean save_sincos_fac;
{
  /* //
  // Legendre functions are precomputed
  // */
  SH_RICK_HIGH_PREC  mphi;
  int  i,m,ios1,lmaxp1;
  if(!rick->initialized){
    fprintf(stderr,"rick_shc2d_pre_reg: error: initialize modules first\n");
    exit(-1);
  }
  lmaxp1 = lmax + 1;
  if(ivec){
    if(!rick->vector_sh_fac_init){
      fprintf(stderr,"rick_shc2d_pre_reg: error: vector harmonics factors not initialized\n");
      exit(-1);
    }
  }
  if((lmax+1)*(lmax+2)/2 > rick->lmsize){
    fprintf(stderr,"rick_shc2d_pre_reg: error: lmax %i out of bounds\n",lmax);
    exit(-1);
  }

  /*
     compute sin/cos factors
  */
  if((!save_sincos_fac)||(!rick->sin_cos_saved)){

    rick_vecrealloc(&rick->sfac,nphi*lmaxp1,"rick_shc2d_pre_reg");
    rick_vecrealloc(&rick->cfac,nphi*lmaxp1,"rick_shc2d_pre_reg");
    for(ios1=i=0;i < nphi;i++){
      for(m=0;m <= lmax;m++,ios1++){
	mphi = (SH_RICK_HIGH_PREC)m*(SH_RICK_HIGH_PREC)phi[i];
	rick->sfac[ios1] = (SH_RICK_PREC)sin(mphi);
	rick->cfac[ios1] = (SH_RICK_PREC)cos(mphi);
      }
    }
    if(save_sincos_fac)
      rick->sin_cos_saved = TRUE;
  }
  if(ivec == 0)
    rick_shc2d_reg_scalar(cslm,lmaxp1,plm,rdatax,rick,ntheta,nphi);
  else
    rick_shc2d_reg_vector(cslm,dslm,lmaxp1,plm,dplm,rdatax,rdatay,rick,
			  theta,ntheta,nphi);

  if(!save_sincos_fac){
    rick_vecrealloc(&rick->sfac,1,"");
    rick_vecrealloc(&rick->cfac,1,"");
  }
}
/* completely irregular output */
void
rick_shc2d_irreg (cslm, dslm, lmax, ivec, rdatax, rdatay, rick, theta, phi, npoints)
     SH_RICK_PREC *cslm;
     SH_RICK_PREC *dslm;
     int lmax;
     int ivec;
     SH_RICK_PREC *rdatax;
     SH_RICK_PREC *rdatay;
     struct rick_module *rick;
     SH_RICK_PREC *theta;
     SH_RICK_PREC *phi;
     int npoints;
{
  /* //
  // Legendre functions are precomputed
  // */
  SH_RICK_HIGH_PREC  dpdt,dpdp,mphi,sin_theta,sfac,cfac;
  SH_RICK_PREC *plm=NULL,*dplm=NULL;
  int  i,k,k2,m,l,lm1;
  if(!rick->initialized){
    fprintf(stderr,"rick_shc2d_pre_reg: error: initialize modules first\n");
    exit(-1);
  }
  if((lmax+1)*(lmax+2)/2 > rick->lmsize){
    fprintf(stderr,"rick_shc2d_pre_reg: error: lmax %i out of bounds\n",lmax);
    exit(-1);
  }
  if(ivec == 0){
    /*

       scalar

    */
    rick_vecrealloc(&plm,rick->lmsize,"rick_shc2d_irreg: mem 1");
    for(i=0;i < npoints;i++){
      /* get legendre function values */
      rick_plmbar1(plm,dplm,ivec,lmax,cos(theta[i]),rick);
      /* m = 0 , l = 0*/
      l=0;
      m=0;
      rdatax[i] = cslm[0] * plm[0];
      for (k=1,k2=2; k < rick->lmsize; k++,k2+=2) {
	m++;
	if (m > l) {
	  m=0;
	  l++;
	}
	//fprintf(stderr,"%5i %5i %11g %11g\n",l,m,cslm[k2],cslm[k2+1]);
	if(m != 0){
	  mphi = (SH_RICK_HIGH_PREC)m*(SH_RICK_HIGH_PREC)phi[i];
	  rdatax[i] += cslm[k2]   * plm[k] * cos(mphi);
	  rdatax[i] += cslm[k2+1] * plm[k] * sin(mphi);
	}else{
	  rdatax[i] += cslm[k2]   * plm[k] ;
	}
      }
    } /* end data loop */

    free(plm);
    /* end scalar part */
  } else {
    /*
       vector harmonics
    */
    rick_vecrealloc(&plm,rick->lmsize,"rick_shc2d_irreg: mem 1");
    rick_vecrealloc(&dplm,rick->lmsize,"rick_shc2d_irreg: mem 2");
    for(i=0;i < npoints;i++){
      /* get legendre function values */
      rick_plmbar1(plm,dplm,ivec,lmax,cos(theta[i]),rick);
      sin_theta = sin(theta[i]);

      rdatax[i] = rdatay[i] = 0.0;
      l = 0;
      m = 0;
      /* start at l = 1 */
      for (k=1,k2=2; k < rick->lmsize; k++,k2+=2) {
	/* loop through l,m */
	m++;
	if (m > l) {
	  m=0;
	  l++;
	}
	lm1 = l - 1;
	//	  fprintf(stderr,"%5i %5i\t %11g %11g\tPA: %11g  PB: %11g\tTA: %11g TB:%11g\n",
	//	  l,m,rick->ell_factor[lm1],plm[ios2+k],
	//	  SH_RICK_FACTOR(l, m) * cslm[k2] ,SH_RICK_FACTOR(l, m) *cslm[k2+1],
	//	  SH_RICK_FACTOR(l, m) * dslm[k2], SH_RICK_FACTOR(l, m) *dslm[k2+1]);
	dpdt = dplm[k] * rick->ell_factor[lm1]; /* d_theta(P_lm) factor */
	dpdp  = ((SH_RICK_PREC)m) * plm[k]/ sin_theta;
	dpdp *= (SH_RICK_PREC)rick->ell_factor[lm1]; /* d_phi (P_lm) factor */

	if(m){
	  mphi = (SH_RICK_HIGH_PREC)m*(SH_RICK_HIGH_PREC)phi[i];
	  sfac = (SH_RICK_PREC)sin(mphi);
	  cfac = (SH_RICK_PREC)cos(mphi);
	}else{
	  mphi = sfac = 0.0;
	  cfac = 1.0;
	}
	/*

	   add up contributions from all l,m

	   u_theta

	*/
	rdatax[i] +=   /* cos term */
	  (cslm[k2]   * dpdt + dslm[k2+1] * dpdp) * cfac;
	rdatax[i] +=   /* sin term */
	  (cslm[k2+1] * dpdt - dslm[k2]   * dpdp) * sfac;
	/*
	   u_phi
	*/
	rdatay[i] +=  // cos term
	  (cslm[k2+1] * dpdp  - dslm[k2]   * dpdt) * cfac;
	rdatay[i] +=   // sin term
	  (- cslm[k2] * dpdp  - dslm[k2+1] * dpdt) * sfac;
      }
    }	/* end phi loop */

    free(plm);
    free(dplm);
  }	/* end vector part */
}

void
rick_shd2c (rdatax, rdatay, lmax, ivec, cslm, dslm, rick)
     SH_RICK_PREC *rdatax;
     SH_RICK_PREC *rdatay;
     int lmax;
     int ivec;
     SH_RICK_PREC *cslm;
     SH_RICK_PREC *dslm;
     struct rick_module *rick;
{
  //
  //	Calculates spherical harmonic coefficients cslm(l,m) of
  //	a scalar (ivec = 0) or vector (ivec=1) function on a sphere.
  //
  //     if ivec == 1, then cslm will be poloidal, and dslm toroidal
  //                   rdata will be nlon*nlat
  //
  //     Coefficients stored with
  //	cosine term and sine term alternating, starting at l=0
  //	and m=0 with m ranging from 0 to l before l is incremented.
  //
  //     Harmonics normalized with mean square = 1.0. Expansion is:
  //     SUM( Plm(cos(theta))*(cp(l,m)*cos(m*phi)+sp(l,m)*sin(m*phi))
  //
  //     Uses FFT in longitude and gaussian integration of spectral
  //     coefficients (for fixed m) times associated Legendre
  //     functions (of same order m) to get expansion coefficients.
  //
  //     Uses Num Rec routine for Gaussian points and weights, which should
  //     be initialized first by a call to rick_init.
  //
  //     Uses recursive routine to generate associated Legendre functions.
  //
  //     INPUT:
  //
  //     lmax    maximum possible degree of expansion (2**n-1). There
  //             are nlon = 2*lmax+2 data points in longitude for each latitude
  //             which has nlat = lmax+1 points
  //
  //     rdatax,rdatay   data((nlon * nlat)) arrays for theta and phi
  //                     components
  //
  //     ic_pd: should be either 0.0_cp or 1.0_cp
  //            if set to 1.0_cp, will expand velocities instead
  //            in this case, data should hold the theta and phi components
  //            of a vector field and cslm will hold the poloidal and toroidal
  //            on output components, respectively
  //
  //     OUTPUT:
  //
  //     cslm,dslm    coefficients, (2*lmsize)
  //
  //     dslm and rdatay will only be referenced when ivec = 1
  //
  //
  // local
  SH_RICK_PREC *plm,*dplm;
  int i;
  if(!rick->initialized){
    fprintf(stderr,"rick_shd2c: error: initialize first\n");
    exit(-1);
  }
  if(lmax != rick->nlat-1){
    fprintf(stderr,"rick_shd2c: error: lmax mismatch: nlat: %i lmax: %i\n",
	    rick->nlat,lmax);
    exit(-1);
  }
  /*
    Legendre functions for one latitude at a time, so that the memory
    needed scales with lmax^2 rather than lmax^3 (12/2026); the
    contributions of the latitudes are summed
  */
  rick_vecalloc(&plm,rick->lmsize,"rick_shd2c: mem 1");
  rick_vecalloc(&dplm,rick->lmsize,"rick_shd2c: mem 2");
  for(i=0;i < rick->nlat;i++){
    rick_plmbar1(plm,dplm,ivec,lmax,rick->gauss_z[i],rick);
    rick_shd2c_rows(rdatax,rdatay,lmax,plm,dplm,ivec,cslm,dslm,rick,
		    i,i+1,0,(i == 0));
  }
  free(plm);
  free(dplm);
}
//
// the actual routine to go from spatial to spectral,
// for comments, see above
//
void
rick_shd2c_pre (rdatax, rdatay, lmax, plm, dplm, ivec, cslm, dslm, rick)
     SH_RICK_PREC *rdatax;
     SH_RICK_PREC *rdatay;
     int lmax;
     SH_RICK_PREC *plm;
     SH_RICK_PREC *dplm;
     int ivec;
     SH_RICK_PREC *cslm;
     SH_RICK_PREC *dslm;
     struct rick_module *rick;
{
  /* all latitudes, with the Legendre functions of all latitudes in plm */
  rick_shd2c_rows(rdatax,rdatay,lmax,plm,dplm,ivec,cslm,dslm,rick,
		  0,rick->nlat,rick->lmsize,1);
}
/*
  analysis kernel for latitude i of the Gauss grid, scalar field: FFT
  of rdatax[ios1 ...], and the contributions of this latitude to the
  coefficients cslm (Gauss weight times the Legendre functions at
  plm + oplm); valuex is work space of nlon+2
*/
static void rick_shd2c_lat_scalar(SH_RICK_PREC *rdatax, SH_RICK_PREC *plm, int oplm,
				  int ios1, int i, SH_RICK_PREC *valuex,
				  SH_RICK_PREC *cslm, struct rick_module *rick)
{
  static int unity = 1;		/* constant */
  SH_RICK_PREC dfact;
  int j,j2,l,m,m2;

  //
  // scalar expansion
  //
  for(j=0;j < rick->nlon;j++){
    valuex[j] = rdatax[ios1 + j];
  }
  //
  // compute the FFT
  //

#ifdef NO_RICK_FORTRAN
  rick_realft_nr((valuex-1),rick->nlat,unity);
  rick_ab2cs(valuex,rick->nlon);
#else
  rick_f90_realft(valuex,&rick->nlat,&unity);
  rick_f90_ab2cs(valuex,&rick->nlon);
#endif
  // sum up for integration
  l = 0;
  m = -1;
  for(j=j2=0;j < rick->lmsize;j++,j2+=2){
    m++;
    if( m >  l ) {
      l++;
      m=0;
    }
    // we incorporate the Gauss integration weight and Plm factors here
    if (m == 0) {
      dfact = ((SH_RICK_PREC)rick->gauss_w[i] * plm[oplm+j])/2.0;
    }else{
      dfact = ((SH_RICK_PREC)rick->gauss_w[i] * plm[oplm+j])/4.0;
    }
    m2 = m * 2;
    cslm[j2]   += valuex[m2]   * dfact; // A coefficient
    cslm[j2+1] += valuex[m2+1] * dfact; // B coefficient
  }	/* end lmsize loop */
}
/*
  analysis kernel for latitude i of the Gauss grid, vector field:
  FFTs of the theta (rdatax) and phi (rdatay) components, and the
  contributions of this latitude to the poloidal (cslm) and toroidal
  (dslm) coefficients; valuex, valuey are work space of nlon+2
*/
static void rick_shd2c_lat_vector(SH_RICK_PREC *rdatax, SH_RICK_PREC *rdatay,
				  SH_RICK_PREC *plm, SH_RICK_PREC *dplm, int oplm,
				  int ios1, int i, SH_RICK_PREC *valuex,
				  SH_RICK_PREC *valuey, SH_RICK_PREC *cslm,
				  SH_RICK_PREC *dslm, struct rick_module *rick)
{
  static int unity = 1;		/* constant */
  SH_RICK_PREC dfact,dpdt,dpdp;
  int j,j2,l,m,m2,lm1;

  //
  // vector field expansion
  //
  for(j=0;j < rick->nlon;j++){
    valuex[j] = rdatax[ios1 + j]; // theta
    valuey[j] = rdatay[ios1 + j]; // phi
  }
  // perform the FFTs on both components
#ifdef NO_RICK_FORTRAN
  rick_realft_nr((valuex-1),rick->nlat,unity);
  rick_realft_nr((valuey-1),rick->nlat,unity);
  rick_ab2cs(valuex,rick->nlon);
  rick_ab2cs(valuey,rick->nlon);
#else
  rick_f90_realft(valuex,&rick->nlat,&unity);
  rick_f90_realft(valuey,&rick->nlat,&unity);
  rick_f90_ab2cs(valuex,&rick->nlon);
  rick_f90_ab2cs(valuey,&rick->nlon);
#endif
  //
  l=1;
  m=-1; // there's no l=0 term
  //
  for(j = 1,j2 = 2;j < rick->lmsize;j++,j2+=2){
    m++;
    if( m >l ) {
      l++;
      m=0;
    }
    lm1 = l - 1;
    if (m == 0){ // ell_factor is 1/sqrt(l(l+1))
      dfact = rick->gauss_w[i] * rick->ell_factor[lm1]/2.0;
    }else{
      dfact = rick->gauss_w[i] * rick->ell_factor[lm1]/4.0;
    }
    //
    // some more factors
    //
    // d_theta(P_lm) factor
    dpdt = dplm[oplm+j];
    // d_phi (P_lm) factor
    dpdp = ((SH_RICK_PREC)m) * plm[oplm+j]/(SH_RICK_PREC)rick->sin_theta[i];
    //
    m2 = m * 2;
    //           print *,m,l,dpdt*dfact,dpdp*dfact
    /* poloidal */
    cslm[j2]   += // poloidal A
      (dpdt * valuex[m2]   - dpdp * valuey[m2+1])*dfact;
    cslm[j2+1] += //   poloidal B
      (dpdt * valuex[m2+1] + dpdp * valuey[m2]  )*dfact;
    /* toroidal */
    dslm[j2]   += // toroidal A
      (-dpdp * valuex[m2+1] - dpdt * valuey[m2]  )*dfact;
    dslm[j2+1] += // toroidal B
      ( dpdp * valuex[m2]   - dpdt * valuey[m2+1])*dfact;
  }
}
static void rick_shd2c_rows (rdatax, rdatay, lmax, plm, dplm, ivec, cslm, dslm, rick, i0, i1, plm_stride, zero)
     SH_RICK_PREC *rdatax;
     SH_RICK_PREC *rdatay;
     int lmax;
     SH_RICK_PREC *plm;
     SH_RICK_PREC *dplm;
     int ivec;
     SH_RICK_PREC *cslm;
     SH_RICK_PREC *dslm;
     struct rick_module *rick;
     int i0;
     int i1;
     int plm_stride;
     int zero;
{
  // local
  SH_RICK_PREC *valuex, *valuey;
  //
  int  lmaxp1,lmaxp1t2,i,ios1,oplm,nlon2;
  // check
  if(!rick->initialized){
    fprintf(stderr,"rick_shd2c_pre: error: initialize first\n");
    exit(-1);
  }
  // check some more and compute bounds
  lmaxp1 = lmax + 1;
  lmaxp1t2 = lmaxp1 * 2;
  nlon2 = rick->nlon + 2;
  if((lmaxp1 != rick->nlat)||(rick->nlon != lmaxp1t2)||
     ((lmax+1)*(lmax+2)/2 != rick->lmsize)){
    fprintf(stderr,"rick_shd2c_pre: dimension error, lmax %i\n",lmax);
    fprintf(stderr,"rick_shd2c_pre: nlon %i nlat %i\n",rick->nlon,rick->nlat);
    fprintf(stderr,"rick_shd2c_pre: lmsize %i\n",rick->lmsize);
    exit(-1);
  }
  /* allocate */
  rick_vecalloc(&valuex,nlon2,"rick_shd2c_pre 1");
  if(ivec)
    rick_vecalloc(&valuey,nlon2,"rick_shd2c_pre 2");

  //
  // initialize the coefficients
  //
  if(zero)			/* start the sums */
    for(i=0;i < rick->lmsize2;i++)
      cslm[i] = 0.0;
  if(ivec){
    if(! rick->vector_sh_fac_init){
      fprintf(stderr,"rick_shd2c_pre: error: vector harmonics factors not initialized\n");
      exit(-1);
    }
    if(zero)
      for(i=0;i < rick->lmsize2;i++)
	dslm[i] = 0.0;
  }
  for(i=i0;i < i1;i++){
    //
    // loop through latitudes
    //
    ios1 = i * rick->nlon;          // offset for data array
    oplm = i * plm_stride;          // offset for Plm array
    //
    if(!ivec)
      rick_shd2c_lat_scalar(rdatax,plm,oplm,ios1,i,valuex,cslm,rick);
    else
      rick_shd2c_lat_vector(rdatax,rdatay,plm,dplm,oplm,ios1,i,valuex,valuey,
			    cslm,dslm,rick);
  }                        // end latitude loop

  free(valuex);
  if(ivec)
    free(valuey);
}


//
// initialize all necessary arrays for Rick type expansion
//
// if ivec == 1, will initialize for velocities/polarizations
//
/* if regular is set, will not initialize the Gauss quadrature
   points */
void
rick_init (lmax, ivec, npoints, nplm, tnplm, rick, regular)
     int lmax;
     int ivec;
     int *npoints;
     int *nplm;
     int *tnplm;
     struct rick_module *rick;
     hc_boolean regular;
{

  // input: lmax,ivec
  // output: npoints,nplm,tnplm
  // local
  SH_RICK_PREC xtemp;
  int i,l;

  //fprintf(stderr,"rick_init: lmax: %i was_called: %i\n",lmax,rick->was_called);

  if(!rick->was_called){
    if(lmax == 0){
      fprintf(stderr,"rick_init: error: lmax is zero: %i\n",lmax);
      exit(-1);
    }
    //
    // test if lmax is 2**n-1
    //
    xtemp = log((SH_RICK_PREC)(lmax+1))/log(2.0);
    if(fabs((int)(xtemp+.5)-xtemp) > 1e-7){
      fprintf(stderr,"rick_init: error: lmax has to be 2**n-1\n");
      fprintf(stderr,"rick_init: maybe use lmax = %i\n",
	      (int)pow(2,(int)(xtemp)+1)-1);
      fprintf(stderr,"rick_init: instead of %i\n",lmax);
      exit(-1);
    }
    //
    // number of longitudinal and latitudinal points
    //
    rick->nlat = lmax + 1;
    rick->nlon = 2 * rick->nlat;
    //
    // number of points in one layer
    //
    *npoints = rick->nlat * rick->nlon;
    rick->old_npoints = *npoints;
    //
    //
    // for coordinate computations
    //
    rick->dphi = RICK_TWOPI / (SH_RICK_PREC)(rick->nlon);
    rick->nlonm1 = rick->nlon - 1;
    //
    // size of tighly packed arrays with l,m indices
    rick->lmsize  = (lmax+1)*(lmax+2)/2;
    rick->lmsize2 = rick->lmsize * 2;          //for A and B
    //
    //
    // size of the Plm array
    *nplm = rick->lmsize * rick->nlat;
    *tnplm = *nplm * (1+ivec);           // for all layers
    rick->old_tnplm = *tnplm;
    rick->old_nplm = *nplm;
    //
    // initialize the Gauss points, at which the latitudes are
    // evaluated
    //
    if(!regular){
      rick_vecalloc(&rick->gauss_z,rick->nlat,"rick_init 1");
      rick_vecalloc(&rick->gauss_w,rick->nlat,"rick_init 2");
      rick_vecalloc(&rick->gauss_theta,rick->nlat,"rick_init 3");
      /*
	 gauss weighting
      */
      rick_gauleg(-1.0,1.0,rick->gauss_z,rick->gauss_w,rick->nlat);
      //
      // theta values of the Gauss quadrature points
      //
      for(i=0;i < rick->nlat;i++){
	rick->gauss_theta[i] = acos(rick->gauss_z[i]);
      }
    }
    //
    // those will be used by plmbar to store some of the factors
    //
    rick_vecalloc(&rick->plm_f1,rick->lmsize,"rick_init 4");
    rick_vecalloc(&rick->plm_f2,rick->lmsize,"rick_init 5");
    rick_vecalloc(&rick->plm_fac1,rick->lmsize,"rick_init 6");
    rick_vecalloc(&rick->plm_fac2,rick->lmsize,"rick_init 7");
    rick_vecalloc(&rick->plm_srt,rick->nlon,"rick_init 8");


    rick->sin_cos_saved = FALSE;

    if(ivec){
      //
      // additional arrays for vector spherical harmonics
      // (perform the computations in SH_RICK_PREC precision)
      //
      rick_vecalloc(&rick->ell_factor,rick->nlat,"rick init 9");
      if(!regular)
	rick_vecalloc(&rick->sin_theta,rick->nlat,"rick init 9");

      // 1/(l(l+1)) factors
      for(i=0,l=1;i < rick->nlat;i++,l++){
	// no l=0 term, obviously
	// go from l=1 to l=lmax+1
	rick->ell_factor[i] = 1.0/sqrt((SH_RICK_PREC)(l*(l+1)));
	if(!regular){
	  rick->sin_theta[i] = sqrt((1.0 - rick->gauss_z[i])*
				    (1.0+rick->gauss_z[i]));
	}
	rick->vector_sh_fac_init = TRUE;
      }
    }else{
      rick->vector_sh_fac_init = FALSE;
    }
    //
    // logic flags
    //
    rick->computed_legendre = FALSE;
    rick->initialized = TRUE;
    rick->was_called = TRUE;
    /*
       save initial call lmax and ivec settings
    */
    rick->old_lmax = lmax;
    rick->old_ivec = ivec;

    /* for regular expansions */
    rick->cfac = rick->sfac = NULL;

    /* end initial branch */
  }else{
    if(lmax != rick->old_lmax){
      fprintf(stderr,"rick_init: error: was init with lmax %i, now: %i. (ivec: %i, now: %i)\n",
	      rick->old_lmax,lmax,rick->old_ivec,ivec);
      exit(-1);
    }
    if(ivec > rick->old_ivec){
      fprintf(stderr,"rick_init: error: original ivec %i, now %i\n",rick->old_ivec,ivec);
      exit(-1);
    }
    *npoints = rick->old_npoints;
    *nplm = rick->old_nplm;
    *tnplm = rick->old_tnplm;
  }
} /* end rick init */


//
// free all arrays that were allocate for the module
//
void
rick_free_module (rick, ivec)
     struct rick_module *rick;
     int ivec;
{
  // input: ivec

  free(rick->gauss_z);
  free(rick->gauss_w);
  free(rick->gauss_theta);
  if(rick->computed_legendre){
    // those are from the Legendre function action

    free(rick->plm_f1);
    free(rick->plm_f2);
    free(rick->plm_fac1);
    free(rick->plm_fac2);
    free(rick->plm_srt);
  }
  if(ivec){
    free(rick->ell_factor);
    free(rick->sin_theta);
  }

}
/*

  recursion factors of rick_plmbar1, which depend only on lmax: computed
  on the first call (the arrays were allocated in rick_init), and on
  later calls, a check that lmax and ivec are compatible with them

*/
static void rick_plm_factors(int ivec, int lmax, struct rick_module *rick)
{
  int i,l,m,k,kstart,l2,mstop;

  if(!rick->computed_legendre) {
    /*
       need to initialize the legendre factors
    */
    if(rick->nlon != (lmax+1)*2){
      fprintf(stderr,"rick_plmbar1: factor mismatch, lmax: %i vs nlon: %i (needs to be (lmax+1)*2)\n",
	      lmax,rick->nlon);
      exit(-1);
    }
    //
    // first call, set up some factors. the arrays were allocated in rick_init
    //
    for(k=0,i=1;k < rick->nlon;k++,i++){
      /* plm_srt[n] = sqrt(n+1) */
      rick->plm_srt[k] = sqrt((SH_RICK_PREC)(i));
    }
    // initialize plm factors
    for(i=0;i < rick->lmsize;i++){
      rick->plm_f1[i] = rick->plm_fac1[i] = 0.0;
      rick->plm_f2[i] = rick->plm_fac2[i] = 0.0;
    }
    //     --case for m > 0
    kstart = 0;
    for(m=1;m <= lmax;m++){
      //     --case for P(m,m)
      kstart += m+1;
      if (m != lmax) {
	//     --case for P(m+1,m)
	k = kstart+m+1;
	//     --case for P(l,m) with l > m+1
	if (m < (lmax-1)) {
	  for(l = m+2;l <= lmax;l++){
	    l2 = l * 2;
	    k = k+l;
	    rick->plm_f1[k] = rick->plm_srt[l2] * rick->plm_srt[l2-2]/
	      (rick->plm_srt[l+m-1] * rick->plm_srt[l-m-1]);
	    rick->plm_f2[k]=(rick->plm_srt[l2] * rick->plm_srt[l-m-2]*rick->plm_srt[l+m-2])/
	      (rick->plm_srt[l2-4] * rick->plm_srt[l+m-1] * rick->plm_srt[l-m-1]);
	  }
	}
      }
    }
    if(ivec){
      //
      // for derivative of Plm with resp. to theta
      // (if we forget to call Plm with ivec=1, but use
      // ivec=1 later, we will notice as all should be zero)
      //
      k=2;
      for(l=2;l<=lmax;l++){
	k++;
	mstop = l - 1;
	for(m=1;m <= mstop;m++){
	  k++;
	  rick->plm_fac1[k] = rick->plm_srt[l-m-1] * rick->plm_srt[l+m]; /* sqrt((l-m)(l+m+1) */
	  rick->plm_fac2[k] = rick->plm_srt[l+m-1] * rick->plm_srt[l-m]; /* sqrt((l+m)(l-m+1) */
	  if(m == 1){		/* multiply with sqrt(2) */
	    rick->plm_fac2[k] = rick->plm_fac2[k] * rick->plm_srt[1];
	  }
	}
	k++;
      }
    } /* end ivec==1 */
    rick->old_lmax = lmax;
    rick->old_ivec = ivec;
    rick->computed_legendre = TRUE;
    /*
       end first call
    */
  }else{
    /*
       subsequent call
    */
    // test if lmax has changed
    if(lmax != rick->old_lmax){
      fprintf(stderr,"rick_plmbar1: error: factors were computed for lmax %in",rick->old_lmax);
      fprintf(stderr,"rick_plmbar1: error: now, lmax is %i\n",lmax);
      exit(-1);
    }
    if(ivec > rick->old_ivec){
      fprintf(stderr,"rick_plmbar1: error: init with %i, now ivec %i\n",rick->old_ivec,ivec);
      exit(-1);
    }
  }
}
/*

  normalized associated Legendre functions P(l,m) for m > 0 at
  z = cos(theta), see rick_plmbar1: P(m,m) from a product of
  sin(theta) terms and the recursion in l, both carried with a
  separate power of two exponent while the values are small

*/
static void rick_plm_sectoral(SH_RICK_PREC *p, int lmax, SH_RICK_PREC z,
			      struct rick_module *rick)
{
  SH_RICK_HIGH_PREC sintsq;
  double sint,qmm,s0,s1,s2,big,small;
  int l,m,k,kstart,lmaxm1,e,eqmm;

  //
  //     P(m,m) = sqrt(4m+2) prod_{k=1}^{m} sin(theta) sqrt((2k-1)/(2k)),
  //     with the product carried as qmm 2^eqmm, and the recursion
  //     in l as s 2^e, see the header
  //
  sintsq = (1.0 - z) * (1.0 + z);
  sint = sqrt((double)sintsq);
  big = ldexp(1.0,RICK_PLM_EXP);
  small = ldexp(1.0,-RICK_PLM_EXP);
  qmm = 1.0;
  eqmm = 0;
  kstart = 0;
  lmaxm1 = lmax - 1;
  for(m = 1;m<=lmax;m++){
    //     --case for P(m,m)
    kstart += m+1;
    qmm *= sint * sqrt((double)(2*m-1)/(double)(2*m));
    if((qmm != 0.0) && (qmm < small)){
      qmm *= big;
      eqmm -= RICK_PLM_EXP;
    }
    e = eqmm;
    s0 = sqrt((double)(4*m+2)) * qmm;
    p[kstart] = (e == 0)?(s0):(ldexp(s0,e));
    if (m != lmax) {
      //     --case for P(m+1,m)
      s1 = (double)z * (double)rick->plm_srt[2*m+2] * s0;
      k = kstart + m + 1;
      p[k] = (e == 0)?(s1):(ldexp(s1,e));
      //     --case for P(l,m) with l > m+1
      if (m < lmaxm1) {
	for(l = m+2;l <= lmax;l++){
	  k += l;
	  s2 = (double)z * (double)rick->plm_f1[k] * s1 -
	    (double)rick->plm_f2[k] * s0;
	  if((e < 0) && (fabs(s2) > big)){
	    /* representable again, scale back */
	    s2 *= small;
	    s1 *= small;
	    e += RICK_PLM_EXP;
	  }
	  p[k] = (e == 0)?(s2):(ldexp(s2,e));
	  s0 = s1;
	  s1 = s2;
	}
      }
    }
  }
}
/*

  derivatives dP(l,m)/dtheta of the functions P(l,m) computed by
  rick_plmbar1, z = cos(theta)

*/
static void rick_plm_derivatives(SH_RICK_PREC *p, SH_RICK_PREC *dp, int lmax,
				 struct rick_module *rick)
{
  int l,m,k,mstop;

  //
  // derivatives
  //
  //     ---derivatives of P(z) wrt theta, where z=cos(theta)
  //
  dp[1] = -p[2];
  dp[2] =  p[1];
  k = 2;
  for(l=2;l <= lmax;l++){
    k++;
    //     treat m=0 and m=l separately
    dp[k] =  -rick->plm_srt[l-1] * rick->plm_srt[l] / rick->plm_srt[1] * p[k+1]; /* m = 0 */
    dp[k+l] = rick->plm_srt[l-1] / rick->plm_srt[1] * p[k+l-1]; /* m = l */
    mstop = l-1;
    for(m=1;m <= mstop;m++){	/* rest */
      k++;
      dp[k] = rick->plm_fac2[k] * p[k-1] - rick->plm_fac1[k] * p[k+1];
      dp[k] *= 0.5;
    }
    k++;
  }
}
void
rick_plmbar1 (p, dp, ivec, lmax, z, rick)
     SH_RICK_PREC *p;
     SH_RICK_PREC *dp;
     int ivec;
     int lmax;
     SH_RICK_PREC z;
     struct rick_module *rick;
{
  //
  //     Evaluates normalized associated Legendre function P(l,m), plm,
  //     as function of  z=cos(colatitude); also derivative dP/d(colatitude),
  //     dp, if ivec is set to 1.0
  //
  //     Uses recurrence relation starting with P(l,l) and {
  //     increasing l keePIng m fixed.
  //
  //     p(k) contains p(l,m)
  //     with k=(l+1)*l/2+m+1; i.e. m increments through range 0
  //     to l before
  //     incrementing l.
  //
  //     Normalization is:
  //
  //     Integral(P(l,m)*P(l,m)*d(cos(theta)))=2.*(2-delta(0,m)),
  //     where delta(i,j) is the Kronecker delta.
  //
  //     This normalization is incorporated into the
  //     recurrence relation which eliminates overflow.
  //     Routine is stable in single and SH_RICK_PREC
  //     precision to
  //     l,m = 511 at least; timing proportional to lmax**2
  //     R.J.O'Connell 7 Sept. 1989; added dp(z) 10 Jan. 1990.
  //
  //     12/2026: P(m,m) used to be computed as the square root of
  //     a product of sin(theta)^2 terms, which underflows for large m
  //     away from the equator, so that results were wrong above
  //     degree ~600 at mid latitudes (errors of 1e-3 at l = 1023,
  //     overflow at l = 2047). P(m,m) is now the product of
  //     sin(theta) sqrt((2k-1)/(2k)) terms, carried with a separate
  //     power of two exponent (value = s 2^e) while it is small, and
  //     the recursion in l continues with that exponent until the
  //     values are representable again, as in the shansyn package
  //     (https://github.com/thwbecker/shansyn, src/plgndr.c). Checked
  //     against SHTOOLS up to l = 2047 (Claude/Anthropic with
  //     T. Becker).
  //
  //     Added precalculation and storage of square roots
  //     srt(k) 31 Dec 1992
  //
  //     this C version by Thorsten Becker, twb@usc.edu
  //
  //     - ALL RICK-> ARRAYS AND P[] AS WELL AS DP[] HAVE BEEN
  //       CONVERTED TO BE ADDRESSED C STYLE 0...N-1
  //
  //
  //
  //  int, intent(in)  lmax, ivec
  //  SH_RICK_PREC,intent(in)  z
  //  SH_RICK_PREC,intent(inout), dimension (lmsize)  p, dp
  //
  // local
  SH_RICK_HIGH_PREC plm,pm1,pm2;
  //
  int l,k,l2;
  if(!rick->initialized){
    fprintf(stderr,"rick_plmbar1: error: module not initialized, call rick_init first\n");
    exit(-1);
  }
  if ((lmax < 0) || (fabs(z) > 1.0)) {
    fprintf(stderr,"rick_plmbar1: error: bad arguments: lmax: %i z: %g\n",
	    lmax,(double)z);
    exit(-1);
  }
  /* recursion factors (first call) and consistency checks */
  rick_plm_factors(ivec,lmax,rick);
  /*

     what follows will be executed for each z

  */
  //     --start calculation of Plm etc.
  //     --case for P(l,0)

  pm2  = 1.0;
  p[0] = 1.0;                   // (0,0)
  if(ivec)
    dp[0] = 0.0;// else, don't refer to this array
  if (lmax == 0){
    fprintf(stderr,"lmax is zero. what the hell?//\n");
    exit(-1);
  }
  pm1  = z;
  p[1] = rick->plm_srt[2] * pm1;             // (1,0)
  k=1;
  for(l = 2;l<=lmax;l++){               // now all (l,0)
    k  += l;
    l2 = l * 2;
    plm = ((SH_RICK_HIGH_PREC)(l2-1) * z * pm1 - (SH_RICK_HIGH_PREC)(l-1) * pm2)/((SH_RICK_HIGH_PREC)l);
    p[k] = rick->plm_srt[l2] * plm;
    pm2 = pm1;
    pm1 = plm;
  }
  //       --case for m > 0
  rick_plm_sectoral(p,lmax,z,rick);
  if(ivec)			/* derivatives with respect to theta */
    rick_plm_derivatives(p,dp,lmax,rick);
}



//
// Returns arrays X and W with N points and weights for
// Gaussian quadrature over interval X1,X2.
// we call this routine with n = nlat = lmax+1
//
// this is from Numerical Recipes, but we changed the indexing to
// 0..n-1
//
//
void
rick_gauleg (x1, x2, x, w, n)
     SH_RICK_PREC x1;
     SH_RICK_PREC x2;
     SH_RICK_PREC *x;
     SH_RICK_PREC *w;
     int n;
{
  //
  // local variables
  //
  int i,j,m;
  SH_RICK_HIGH_PREC p1,p2,p3,pp,xl,xm,z,z1;
  //
  pp = 0.0;			/* for copiler */
  m=(n+1)/2;
  xm=0.5*(x2+x1);
  xl=0.5*(x2-x1);
  for(i=0;i < m;i++){
    z = cos(RICK_PI * (i+.75)/(n+.5));
    z1 = -2.0;
    while(fabs(z-z1) > 5.e-15){
      p1 = 1.0;
      p2 = 0.0;
      for(j = 1;j <= n;j++){
	p3 = p2;
	p2 = p1;
	p1 = ((2.0*(SH_RICK_HIGH_PREC)j - 1.0) * z * p2 -(j- 1.0)*p3)/(SH_RICK_HIGH_PREC)j;
      }
      pp = (SH_RICK_HIGH_PREC)n*(z*p1-p2)/(z*z-1.0);
      z1 = z;
      z = z1-p1/pp;
    }
    x[i] = xm - xl*z;
    x[n-i-1] = xm+xl*z;
    w[i] = 2.0*xl/((1.0-z*z)*pp*pp);
    w[n-i-1] = w[i];
  }
}
