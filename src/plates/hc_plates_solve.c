#include "hc.h"
/*

  LINEAR ALGEBRA FOR THE PLATE MOTION COMPUTATION (see hc_plates.c)

  Written by Claude (Anthropic) in collaboration with Thorsten Becker
  (thwbecker@post.harvard.edu), December 2026.

  hc_plates_svd_solve: minimum norm least squares solution of A x = b
  for a square matrix A by singular value decomposition (one sided
  Jacobi method of Hestenes), neglecting singular values below tol times
  the largest one

  hc_plates_inv3: inverse of a 3 x 3 matrix

*/
#define HC_PLATE_SVD_MAXSWEEP 100

/*

  returns the number of singular values used. a[n*n] column major (not
  changed), b[n], x[n], sval[n] (singular values, descending)

*/
int hc_plates_svd_solve(double *a, int n, double *b, double *x, double *sval,
			double tol)
{
  double *u,*v,*up,*uq,*vp,*vq,alpha,beta,gamma,zeta,t,c,s,tmp,ub;
  int i,j,k,p,q,sweep,rotated,nused,*order;

  u = (double *)malloc(sizeof(double)*n*n);
  v = (double *)calloc(n*n,sizeof(double));
  order = (int *)malloc(sizeof(int)*n);
  if((!u)||(!v)||(!order))
    HC_MEMERROR("hc_plates_svd_solve");
  memcpy(u,a,sizeof(double)*n*n);
  for(i=0;i < n;i++)
    v[i*n+i] = 1.0;
  /* orthogonalize the columns of u by plane rotations */
  for(sweep=0;sweep < HC_PLATE_SVD_MAXSWEEP;sweep++){
    rotated = 0;
    for(p=0;p < n-1;p++){
      for(q=p+1;q < n;q++){
	up = u + p*n;
	uq = u + q*n;
	alpha = beta = gamma = 0.0;
	for(i=0;i < n;i++){
	  alpha += up[i]*up[i];
	  beta += uq[i]*uq[i];
	  gamma += up[i]*uq[i];
	}
	if(fabs(gamma) <= 1.0e-15*sqrt(alpha*beta))
	  continue;
	rotated = 1;
	zeta = (beta - alpha)/(2.0*gamma);
	t = ((zeta >= 0)?(1.0):(-1.0))/(fabs(zeta) + sqrt(1.0 + zeta*zeta));
	c = 1.0/sqrt(1.0 + t*t);
	s = c*t;
	for(i=0;i < n;i++){
	  tmp = up[i];
	  up[i] = c*tmp - s*uq[i];
	  uq[i] = s*tmp + c*uq[i];
	}
	vp = v + p*n;
	vq = v + q*n;
	for(i=0;i < n;i++){
	  tmp = vp[i];
	  vp[i] = c*tmp - s*vq[i];
	  vq[i] = s*tmp + c*vq[i];
	}
      }
    }
    if(!rotated)
      break;
  }
  if(sweep == HC_PLATE_SVD_MAXSWEEP)
    fprintf(stderr,"hc_plates_svd_solve: WARNING: no convergence after %i sweeps\n",sweep);
  /* singular values and normalized left singular vectors */
  for(j=0;j < n;j++){
    s = 0.0;
    for(i=0;i < n;i++)
      s += u[j*n+i]*u[j*n+i];
    s = sqrt(s);
    sval[j] = s;
    if(s > 0)
      for(i=0;i < n;i++)
	u[j*n+i] /= s;
    order[j] = j;
  }
  /* descending order */
  for(j=0;j < n-1;j++){
    for(k=j+1;k < n;k++){
      if(sval[order[k]] > sval[order[j]]){
	i = order[j];
	order[j] = order[k];
	order[k] = i;
      }
    }
  }
  /* x = sum_j v_j (u_j . b) / s_j */
  for(i=0;i < n;i++)
    x[i] = 0.0;
  nused = 0;
  for(k=0;k < n;k++){
    j = order[k];
    if(sval[j] <= tol*sval[order[0]])
      continue;
    nused++;
    ub = 0.0;
    for(i=0;i < n;i++)
      ub += u[j*n+i]*b[i];
    ub /= sval[j];
    for(i=0;i < n;i++)
      x[i] += v[j*n+i]*ub;
  }
  /* return the singular values in descending order */
  for(k=0;k < n;k++)
    u[k] = sval[order[k]];
  for(k=0;k < n;k++)
    sval[k] = u[k];
  free(u);
  free(v);
  free(order);
  return nused;
}
/*

  inverse of a 3 x 3 matrix (row major)

*/
void hc_plates_inv3(double *a, double *ai)
{
  double det;

  ai[0] = a[4]*a[8] - a[5]*a[7];
  ai[1] = a[2]*a[7] - a[1]*a[8];
  ai[2] = a[1]*a[5] - a[2]*a[4];
  ai[3] = a[5]*a[6] - a[3]*a[8];
  ai[4] = a[0]*a[8] - a[2]*a[6];
  ai[5] = a[2]*a[3] - a[0]*a[5];
  ai[6] = a[3]*a[7] - a[4]*a[6];
  ai[7] = a[1]*a[6] - a[0]*a[7];
  ai[8] = a[0]*a[4] - a[1]*a[3];
  det = a[0]*ai[0] + a[1]*ai[3] + a[2]*ai[6];
  if(fabs(det) < 1.0e-300)
    HC_ERROR("hc_plates_inv3","singular matrix");
  ai[0] /= det;
  ai[1] /= det;
  ai[2] /= det;
  ai[3] /= det;
  ai[4] /= det;
  ai[5] /= det;
  ai[6] /= det;
  ai[7] /= det;
  ai[8] /= det;
}
