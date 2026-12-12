#include "hc.h"
/*

  test of the normalized associated Legendre functions of the Rick
  spherical harmonics routines (rick_plmbar1) and of the Gauss-Legendre
  points and weights (rick_gauleg): with the lmax+1 Gauss points of the
  grid for lmax, the quadrature of P(l,m)^2 is exact for all l <= lmax,
  so

     sum_i w_i P(l,m)(z_i)^2 = 2 (2 - delta(m,0))

  (the normalization of rick_plmbar1) must hold to round off for all l,
  m. Before 12/2026, P(m,m) underflowed for large m away from the
  equator, which this test detects for lmax = 1023 (errors of order 1).

  usage: sh_legendre_test [lmax, 1023] [tolerance, 1e-10]

  prints the largest relative error and its l, m, and exits with 1 if
  it exceeds the tolerance

  Claude (Anthropic) with Thorsten Becker, 12/2026

*/
int main(int argc, char **argv)
{
  struct sh_lms *exp = NULL;
  struct rick_module *rick;
  SH_RICK_PREC *p;
  double *acc,tol,err,emax,expect;
  int lmax,i,k,l,m,lmax_err,m_err;

  lmax = (argc > 1)?(atoi(argv[1])):(1023);
  tol = (argc > 2)?(atof(argv[2])):(1e-10);
  /* Gauss points and weights of the grid for lmax */
  sh_allocate_and_init(&exp,1,lmax,SH_RICK,0,FALSE,FALSE);
  rick = &(exp[0].rick);
  p = (SH_RICK_PREC *)malloc(sizeof(SH_RICK_PREC)*rick->lmsize);
  acc = (double *)calloc(rick->lmsize,sizeof(double));
  if((!p)||(!acc))
    HC_MEMERROR("sh_legendre_test");
  for(i=0;i < rick->nlat;i++){
    rick_plmbar1(p,p,0,lmax,rick->gauss_z[i],rick);
    for(k=0;k < rick->lmsize;k++)
      acc[k] += (double)rick->gauss_w[i]*(double)p[k]*(double)p[k];
  }
  emax = 0.0;
  lmax_err = m_err = -1;
  k = 0;
  for(l=0;l <= lmax;l++){
    for(m=0;m <= l;m++){
      expect = (m == 0)?(2.0):(4.0);
      err = fabs(acc[k]/expect - 1.0);
      if(err > emax){
	emax = err;
	lmax_err = l;
	m_err = m;
      }
      k++;
    }
  }
  printf("lmax %i: max relative normalization error %.2e at l = %i, m = %i %s\n",
	 lmax,emax,lmax_err,m_err,(emax > tol)?("FAILED"):("ok"));
  free(p);
  free(acc);
  return (emax > tol)?(1):(0);
}
