#include "hc.h"
#include <time.h>
/*

  TESTS OF THE PLATE GEOMETRY (hc_plates_geom.c)

  Written by Claude (Anthropic) in collaboration with Thorsten Becker
  (thwbecker@post.harvard.edu), December 2026.

  usage:

  hc_plates_test synth [ntrial, 20] [seed, 1]

  synthetic plate geometries with exactly known answers:

  a) partitions of the sphere by k = 3 ... 6 great circles (random,
  and including the equator and meridians through the poles):
  the plate of a point x is given by the signs of n_i . x. Checked
  are the plate of every point of a Gauss grid and of random
  latitude rows, the plate areas (against a fine quadrature with the
  exact classification, and their sum against 4 pi), and the
  invariance of the areas under a random rotation of the input

  b) random simple polygons (convex and star shaped, radii from
  0.01 to 60 deg, centers also at the poles and on the date line),
  several per trial, as plates in a background plate with holes:
  the truth is a point in polygon test in the gnomonic projection
  centered on each polygon (great circles are straight lines
  there), the areas are compared with 2 pi minus the sum of the
  turning angles (Gauss-Bonnet)

  hc_plates_test file boundaries [nrot, 10] [dx, 0.1] [seed, 1]

  real plate boundaries: the partition of a dx grid (no point in no
  or several plates), the time for that, and for nrot random
  rotations of the input, the invariance of the plate areas and
  of the plates of random points

  hc_plates_test locate boundaries < lon lat ...

  plate codes of points

  exit status: number of failed checks

*/
#define HC_PT_TOL_AREA 1.0e-10	/* exact area comparisons [sr] */
static int hc_pt_debug = 0;

static unsigned long long hc_pt_state = 88172645463325252ULL;
static double hc_pt_rand(void)	/* xorshift64, uniform in [0,1) */
{
  hc_pt_state ^= hc_pt_state << 13;
  hc_pt_state ^= hc_pt_state >> 7;
  hc_pt_state ^= hc_pt_state << 17;
  return (double)(hc_pt_state >> 11)*(1.0/9007199254740992.0);
}
static void hc_pt_randvec(double *x)	/* uniform on the sphere */
{
  double z,phi,rho;

  z = 2.0*hc_pt_rand() - 1.0;
  phi = 2.0*HC_PI*hc_pt_rand();
  rho = sqrt(1.0 - z*z);
  x[0] = rho*cos(phi);
  x[1] = rho*sin(phi);
  x[2] = z;
}
/* scalar product of two 3-vectors */
static double hc_pt_dot(double *a, double *b)
{
  return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}
/* cross product c = a x b */
static void hc_pt_cross(double *a, double *b, double *c)
{
  c[0] = a[1]*b[2] - a[2]*b[1];
  c[1] = a[2]*b[0] - a[0]*b[2];
  c[2] = a[0]*b[1] - a[1]*b[0];
}
/* scale a 3-vector to unit length */
static void hc_pt_normalize(double *a)
{
  double n;

  n = sqrt(hc_pt_dot(a,a));
  a[0] /= n;
  a[1] /= n;
  a[2] /= n;
}
/* unit vector to longitude and latitude [deg] */
static void hc_pt_x2lonlat(double *x, double *lon, double *lat)
{
  *lat = asin((x[2] > 1)?(1):((x[2] < -1)?(-1):(x[2])))/PIOVERONEEIGHTY;
  *lon = atan2(x[1],x[0])/PIOVERONEEIGHTY;
}
/* random rotation matrix (row major) */
static void hc_pt_randrot(double *rot)
{
  double a[3],b[3],c[3];

  hc_pt_randvec(a);
  do{
    hc_pt_randvec(b);
  }while(fabs(hc_pt_dot(a,b)) > 0.9);
  hc_pt_cross(a,b,c);
  hc_pt_normalize(c);
  hc_pt_cross(c,a,b);
  rot[0] = a[0];
  rot[1] = a[1];
  rot[2] = a[2];
  rot[3] = b[0];
  rot[4] = b[1];
  rot[5] = b[2];
  rot[6] = c[0];
  rot[7] = c[1];
  rot[8] = c[2];
}
static void hc_pt_rotate(double *rot, double *x, double *y)
{
  y[0] = rot[0]*x[0] + rot[1]*x[1] + rot[2]*x[2];
  y[1] = rot[3]*x[0] + rot[4]*x[1] + rot[5]*x[2];
  y[2] = rot[6]*x[0] + rot[7]*x[1] + rot[8]*x[2];
}
/* add a segment with points x[3*n] (unit vectors) */
static void hc_pt_addseg(struct hc_pseg **seg, int *nseg, char *a, char *b,
			 int n, double *x)
{
  struct hc_pseg *s;
  int i;

  *seg = (struct hc_pseg *)realloc(*seg,sizeof(struct hc_pseg)*(*nseg+1));
  s = *seg + *nseg;
  memset(s,0,sizeof(struct hc_pseg));
  strncpy(s->a,a,HC_PLATE_CODE_LEN);
  strncpy(s->b,b,HC_PLATE_CODE_LEN);
  s->n = n;
  s->lon = (double *)malloc(sizeof(double)*n);
  s->lat = (double *)malloc(sizeof(double)*n);
  for(i=0;i < n;i++)
    hc_pt_x2lonlat((x+3*i),(s->lon+i),(s->lat+i));
  *nseg += 1;
}
/* copy of segments, rotated */
static struct hc_pseg *hc_pt_rotsegs(struct hc_pseg *seg, int nseg, double *rot)
{
  struct hc_pseg *r;
  int i,k;
  double x[3],y[3];

  r = (struct hc_pseg *)malloc(sizeof(struct hc_pseg)*nseg);
  for(i=0;i < nseg;i++){
    r[i] = seg[i];
    r[i].lon = (double *)malloc(sizeof(double)*seg[i].n);
    r[i].lat = (double *)malloc(sizeof(double)*seg[i].n);
    for(k=0;k < seg[i].n;k++){
      hc_plates_lonlat2x(seg[i].lon[k],seg[i].lat[k],x);
      hc_pt_rotate(rot,x,y);
      hc_pt_x2lonlat(y,(r[i].lon+k),(r[i].lat+k));
    }
  }
  return r;
}
/* plate index of a single point */
static int hc_pt_locate(struct hc_plates *pl, double *x)
{
  double lon,lat;
  int id,nn,nm;

  hc_pt_x2lonlat(x,&lon,&lat);
  hc_plates_rasterize(pl,1,&lat,1,lon,1.0,&id,&nn,&nm);
  return id;
}
static int hc_pt_code_index(struct hc_plates *pl, char *code)
{
  int i;

  for(i=0;i < pl->np;i++)
    if(strcmp(pl->code[i],code) == 0)
      return i;
  return -1;
}
/*

  great circle partitions

*/
static void hc_pt_gc_code(int k, double *n, double *x, char *code)
{
  int i;

  code[0] = 'G';
  for(i=0;i < k;i++)
    code[1+i] = (hc_pt_dot((n+3*i),x) > 0)?('1'):('0');
  code[1+k] = 0;
}
static double hc_pt_gc_mindist(int k, double *n, double *x)
{
  int i;
  double d,dmin;

  dmin = 10;
  for(i=0;i < k;i++){
    d = fabs(hc_pt_dot((n+3*i),x));
    if(d < dmin)
      dmin = d;
  }
  return dmin;
}
/*
  boundary segments of the partition of the sphere by k great circles
  with unit normals n[3*k]: each circle is cut at its intersections
  with the others, and each piece separates the two regions whose sign
  codes (hc_pt_gc_code) differ only for that circle. Returns 0 if
  circles are nearly concurrent, in which case the trial is rejected
*/
static int hc_pt_gc_segments(int k, double *n, struct hc_pseg **seg, int *nseg)
{
  int i,j,m,np,ip,nsub,q;
  double e1[3],e2[3],t[3],p[3],ang[20],ta,tb,tm,mid[3],*pts,th;
  char ca[HC_PLATE_CODE_LEN+1],cb[HC_PLATE_CODE_LEN+1];

  *seg = NULL;
  *nseg = 0;
  for(i=0;i < k;i++){
    t[0] = 0.3;
    t[1] = -0.5;
    t[2] = 0.8;
    hc_pt_cross((n+3*i),t,e1);
    hc_pt_normalize(e1);
    hc_pt_cross((n+3*i),e1,e2);
    np = 0;
    for(j=0;j < k;j++){
      if(j == i)
	continue;
      hc_pt_cross((n+3*i),(n+3*j),p);
      hc_pt_normalize(p);
      ang[np++] = atan2(hc_pt_dot(p,e2),hc_pt_dot(p,e1));
      ang[np++] = atan2(-hc_pt_dot(p,e2),-hc_pt_dot(p,e1));
    }
    qsort(ang,np,sizeof(double),hc_dbl_cmp);
    for(ip=0;ip < np;ip++){
      ta = ang[ip];
      tb = (ip+1 < np)?(ang[ip+1]):(ang[0] + 2.0*HC_PI);
      if(tb - ta < 1.0e-3)	/* near concurrent circles, reject */
	return 0;
      tm = 0.5*(ta+tb);
      for(m=0;m < 3;m++)
	mid[m] = e1[m]*cos(tm) + e2[m]*sin(tm);
      nsub = (int)ceil((tb-ta)/(60.0*PIOVERONEEIGHTY));
      pts = (double *)malloc(sizeof(double)*3*(nsub+1));
      for(q=0;q <= nsub;q++){
	th = ta + (tb-ta)*q/nsub;
	for(m=0;m < 3;m++)
	  pts[3*q+m] = e1[m]*cos(th) + e2[m]*sin(th);
      }
      /* the two regions on either side differ only in sign i: signs of
	 the other circles at the midpoint, sign i set explicitly */
      hc_pt_gc_code(k,n,mid,ca);
      hc_pt_gc_code(k,n,mid,cb);
      ca[1+i] = '1';
      cb[1+i] = '0';
      hc_pt_addseg(seg,nseg,ca,cb,nsub+1,pts);
      free(pts);
    }
  }
  return 1;
}
/* compare plate ids with the truth on rows; returns mismatches */
static int hc_pt_gc_check_rows(struct hc_plates *pl, int k, double *n,
			       int nlat, double *lat, int nlon, double lon0,
			       double dlon, int *nchecked)
{
  int *id,i,j,nn,nm,bad;
  double x[3];
  char code[HC_PLATE_CODE_LEN+1];

  id = (int *)malloc(sizeof(int)*nlat*nlon);
  hc_plates_rasterize(pl,nlat,lat,nlon,lon0,dlon,id,&nn,&nm);
  bad = 0;
  for(i=0;i < nlat;i++){
    for(j=0;j < nlon;j++){
      hc_plates_lonlat2x(lon0+j*dlon,lat[i],x);
      if(hc_pt_gc_mindist(k,n,x) < 1.0e-9)
	continue;
      hc_pt_gc_code(k,n,x,code);
      *nchecked += 1;
      if((id[i*nlon+j] < 0)||(strcmp(pl->code[id[i*nlon+j]],code) != 0)){
	if(hc_pt_debug && (bad < 4))
	  fprintf(stderr,"   wrong: lon %.4f lat %.4f truth %s got %s, lonref %.4f\n",
		  lon0+j*dlon,lat[i],code,(id[i*nlon+j] >= 0)?(pl->code[id[i*nlon+j]]):("none"),
		  pl->lonref);
	bad++;
      }
    }
  }
  free(id);
  return bad;
}
static int hc_pt_synth_gc(int ntrial)
{
  int trial,k,i,nseg,nchecked,bad,badtot,ip,ig,nlat,nlon,nfail,q;
  double *n,lat[1024],x[3],*qarea,area_err,area_tot,rot[9],dmax,*a0;
  FILE *out;
  struct hc_pseg *seg,*rseg;
  struct hc_plates pl,pr;
  struct sh_lms *e = NULL;
  struct rick_module *rick;
  char code[HC_PLATE_CODE_LEN+1];

  nfail = 0;
  /* fine Gauss grid for the area quadrature */
  sh_allocate_and_init(&e,1,511,SH_RICK,0,FALSE,FALSE);
  rick = &(e[0].rick);
  for(trial=0;trial < ntrial;trial++){
    k = 3 + trial%4;
    n = (double *)malloc(sizeof(double)*3*k);
    do{
      for(i=0;i < k;i++)
	hc_pt_randvec((n+3*i));
      if(trial%3 == 1){		/* equator and a meridian (through the poles) */
	n[0] = 0;
	n[1] = 0;
	n[2] = 1;
	n[3] = -sin(0.7);
	n[4] = cos(0.7);
	n[5] = 0;
      }
      if(trial%3 == 2){		/* two meridians, one at the date line */
	n[0] = 0;
	n[1] = 1;
	n[2] = 0;
	n[3] = -sin(1.9);
	n[4] = cos(1.9);
	n[5] = 0;
      }
    }while(!hc_pt_gc_segments(k,n,&seg,&nseg));
    if(hc_pt_debug > 1){		/* write the segments for inspection */
      out = fopen("hc_plates_test.dig","w");
      for(i=0;i < nseg;i++){
	fprintf(out,"%s-%s\n",seg[i].a,seg[i].b);
	for(q=0;q < seg[i].n;q++)
	  fprintf(out,"%.15e,%.15e\n",seg[i].lon[q],seg[i].lat[q]);
	fprintf(out,"*** end of line segment ***\n");
      }
      fclose(out);
    }
    hc_plates_init(&pl);
    hc_plates_build(&pl,seg,nseg,"synthetic",FALSE);
    /* Gauss grid rows */
    nlat = rick->nlat;
    for(i=0;i < nlat;i++)
      lat[i] = 90.0 - rick->gauss_theta[i]/PIOVERONEEIGHTY;
    nchecked = 0;
    bad = hc_pt_gc_check_rows(&pl,k,n,nlat,lat,rick->nlon,0.0,rick->dphi/PIOVERONEEIGHTY,&nchecked);
    /* random latitude rows with random longitude offsets */
    badtot = bad;
    for(i=0;i < 200;i++){
      lat[0] = asin(2.0*hc_pt_rand()-1.0)/PIOVERONEEIGHTY;
      badtot += hc_pt_gc_check_rows(&pl,k,n,1,lat,500,360.0*hc_pt_rand()-180.0,360.0/500,&nchecked);
    }
    /* areas: sum, and quadrature with the exact classification */
    qarea = (double *)calloc(pl.np,sizeof(double));
    nlon = rick->nlon;
    for(i=0;i < nlat;i++){
      for(ig=0;ig < nlon;ig++){
	hc_plates_lonlat2x(ig*rick->dphi/PIOVERONEEIGHTY,90.0-rick->gauss_theta[i]/PIOVERONEEIGHTY,x);
	hc_pt_gc_code(k,n,x,code);
	ip = hc_pt_code_index(&pl,code);
	if(ip >= 0)
	  qarea[ip] += rick->gauss_w[i]*rick->dphi;
      }
    }
    area_err = area_tot = 0.0;
    for(ip=0;ip < pl.np;ip++){
      area_tot += pl.area[ip];
      if(fabs(pl.area[ip]-qarea[ip]) > area_err)
	area_err = fabs(pl.area[ip]-qarea[ip]);
    }
    /* rotation invariance of the areas */
    hc_pt_randrot(rot);
    rseg = hc_pt_rotsegs(seg,nseg,rot);
    hc_plates_init(&pr);
    hc_plates_build(&pr,rseg,nseg,"synthetic rotated",FALSE);
    dmax = 0.0;
    a0 = pl.area;
    for(ip=0;ip < pl.np;ip++)
      if(fabs(a0[ip]-pr.area[hc_pt_code_index(&pr,pl.code[ip])]) > dmax)
	dmax = fabs(a0[ip]-pr.area[hc_pt_code_index(&pr,pl.code[ip])]);
    printf("great circles k=%i: %2i plates, %7i points checked, %i wrong, area sum - 4 pi %.1e, quadrature diff %.1e, rotation diff %.1e\n",
	   k,pl.np,nchecked,badtot,area_tot-4.0*HC_PI,area_err,dmax);
    if(badtot || (fabs(area_tot-4.0*HC_PI) > HC_PT_TOL_AREA) || (area_err > 2.0e-2) ||
       (dmax > HC_PT_TOL_AREA))
      nfail++;
    free(qarea);
    free(n);
    hc_plates_free(&pl);
    hc_plates_free(&pr);
    hc_plates_free_segments(seg,nseg);
    hc_plates_free_segments(rseg,nseg);
  }
  sh_free_expansion(e,1);
  return nfail;
}
/*

  random simple polygons

*/
struct hc_pt_poly{
  int n;
  double c[3];			/* center */
  double *v;			/* vertices, counterclockwise, closed */
};
/* gnomonic projection on the tangent plane at c, basis e1, e2 */
static void hc_pt_gnomonic(double *c, double *e1, double *e2, double *x,
			   double *px, double *py)
{
  double d;

  d = hc_pt_dot(c,x);
  *px = hc_pt_dot(e1,x)/d;
  *py = hc_pt_dot(e2,x)/d;
}
static void hc_pt_basis(double *c, double *e1, double *e2)
{
  double t[3];

  t[0] = 0.31;
  t[1] = 0.87;
  t[2] = -0.4;
  if(fabs(hc_pt_dot(t,c)) > 0.9){
    t[0] = 0.9;
    t[1] = -0.2;
    t[2] = 0.1;
  }
  hc_pt_cross(c,t,e1);
  hc_pt_normalize(e1);
  hc_pt_cross(c,e1,e2);
}
/* exact point in polygon (polygon within 60 deg of its center) */
static int hc_pt_poly_inside(struct hc_pt_poly *p, double *x)
{
  double e1[3],e2[3],px,py,ax,ay,bx,by;
  int i,in;

  if(hc_pt_dot(p->c,x) < 0.3)
    return 0;
  hc_pt_basis(p->c,e1,e2);
  hc_pt_gnomonic(p->c,e1,e2,x,&px,&py);
  in = 0;
  for(i=0;i < p->n-1;i++){
    hc_pt_gnomonic(p->c,e1,e2,(p->v+3*i),&ax,&ay);
    hc_pt_gnomonic(p->c,e1,e2,(p->v+3*(i+1)),&bx,&by);
    if(((ay > py) != (by > py))&&(px < ax + (py-ay)*(bx-ax)/(by-ay)))
      in = !in;
  }
  return in;
}
/* distance of x from the polygon boundary, approximate (vertex/edge planes) */
static double hc_pt_poly_bdist(struct hc_pt_poly *p, double *x)
{
  double nrm[3],d,dmin;
  int i;

  dmin = 10;
  for(i=0;i < p->n-1;i++){
    hc_pt_cross((p->v+3*i),(p->v+3*(i+1)),nrm);
    hc_pt_normalize(nrm);
    d = fabs(hc_pt_dot(nrm,x));
    if(d < dmin)
      dmin = d;
  }
  return dmin;
}
/* area from the turning angles (Gauss-Bonnet), counterclockwise polygon */
static double hc_pt_poly_area(struct hc_pt_poly *p)
{
  int i,m;
  double turn,*a,*b,*c,t1[3],t2[3],s[3];

  m = p->n-1;
  turn = 0.0;
  for(i=0;i < m;i++){
    a = p->v + 3*((i+m-1)%m);
    b = p->v + 3*i;
    c = p->v + 3*((i+1)%m);
    /* tangents at b: incoming direction and outgoing direction */
    hc_pt_cross(a,b,s);
    hc_pt_cross(s,b,t1);	/* direction of travel at b, coming from a */
    hc_pt_normalize(t1);
    hc_pt_cross(b,c,s);
    hc_pt_cross(s,b,t2);	/* direction at b towards c */
    hc_pt_normalize(t2);
    hc_pt_cross(t1,t2,s);
    turn += atan2(hc_pt_dot(s,b),hc_pt_dot(t1,t2));
  }
  return 2.0*HC_PI - turn;
}
static void hc_pt_make_poly(struct hc_pt_poly *p, double *c, double rad,
			    int nv, hc_boolean star)
{
  double e1[3],e2[3],r,phi;
  int i,m;

  p->n = nv+1;
  memcpy(p->c,c,sizeof(double)*3);
  p->v = (double *)malloc(sizeof(double)*3*(nv+1));
  hc_pt_basis(c,e1,e2);
  for(i=0;i < nv;i++){
    phi = 2.0*HC_PI*i/nv;
    r = rad;
    if(star && (i%2))
      r *= 0.35;
    for(m=0;m < 3;m++)
      p->v[3*i+m] = c[m]*cos(r) + (e1[m]*cos(phi) + e2[m]*sin(phi))*sin(r);
  }
  memcpy((p->v+3*nv),p->v,sizeof(double)*3);
}
static int hc_pt_synth_poly(int ntrial)
{
  int trial,npoly,i,j,k,nseg,nchecked,bad,ip,id,truth,nfail,nv;
  struct hc_pt_poly poly[3];
  struct hc_pseg *seg;
  struct hc_plates pl;
  double c[3],rad[3],x[3],aerr,atot,abg,dmin,dmax_center;
  char code[32];
  hc_boolean ok;

  nfail = 0;
  for(trial=0;trial < ntrial;trial++){
    npoly = 1 + trial%3;
    /* non-overlapping polygons */
    do{
      ok = TRUE;
      for(i=0;i < npoly;i++){
	hc_pt_randvec(c);
	if((trial%5 == 1)&&(i == 0)){	/* at a pole */
	  c[0] = c[1] = 0;
	  c[2] = (trial%2)?(1):(-1);
	}
	if((trial%5 == 2)&&(i == 0)){	/* on the date line */
	  c[0] = -cos(0.3);
	  c[1] = 0;
	  c[2] = sin(0.3);
	}
	rad[i] = pow(10.0,-2.0 + 3.78*hc_pt_rand())*PIOVERONEEIGHTY; /* 0.01 ... 60 deg */
	if(trial%7 == 3)
	  rad[i] = 0.01*PIOVERONEEIGHTY;
	nv = 3 + (int)(20*hc_pt_rand());
	hc_pt_make_poly((poly+i),c,rad[i],(trial%2)?(2*nv):(nv),(trial%2)?(TRUE):(FALSE));
	for(j=0;j < i;j++)
	  if(acos(hc_pt_dot(poly[i].c,poly[j].c)) < rad[i] + rad[j] + 1.0e-3)
	    ok = FALSE;
      }
      if(!ok)
	for(i=0;i < npoly;i++)
	  free(poly[i].v);
    }while(!ok);
    seg = NULL;
    nseg = 0;
    for(i=0;i < npoly;i++){
      snprintf(code,32,"P%i",i+1);
      hc_pt_addseg(&seg,&nseg,code,"BG",poly[i].n,poly[i].v);
    }
    hc_plates_init(&pl);
    hc_plates_build(&pl,seg,nseg,"polygons",FALSE);
    /* points: random, and dense around each polygon */
    nchecked = bad = 0;
    for(k=0;k < 20000;k++){
      if(k%2){
	hc_pt_randvec(x);
      }else{
	i = k%npoly;		/* within 1.5 radii of a polygon center */
	do{
	  hc_pt_randvec(x);
	  dmax_center = 1.5*rad[i] + 1e-9;
	  for(j=0;j < 3;j++)
	    x[j] = poly[i].c[j] + tan(dmax_center)*x[j]*hc_pt_rand();
	  hc_pt_normalize(x);
	}while(acos(hc_pt_dot(x,poly[i].c)) > dmax_center);
      }
      dmin = 10;
      truth = -1;
      for(i=0;i < npoly;i++){
	if(hc_pt_dot(x,poly[i].c) > 0.3)
	  if(hc_pt_poly_bdist((poly+i),x) < dmin)
	    dmin = hc_pt_poly_bdist((poly+i),x);
	if(hc_pt_poly_inside((poly+i),x))
	  truth = i;
      }
      if(dmin < 1.0e-12)
	continue;
      if(truth >= 0)
	snprintf(code,32,"P%i",truth+1);
      else
	snprintf(code,32,"BG");
      id = hc_pt_locate(&pl,x);
      nchecked++;
      if((id < 0)||(strcmp(pl.code[id],code) != 0))
	bad++;
    }
    /* areas against Gauss-Bonnet */
    aerr = atot = 0.0;
    abg = 4.0*HC_PI;
    for(i=0;i < npoly;i++){
      snprintf(code,32,"P%i",i+1);
      ip = hc_pt_code_index(&pl,code);
      if(fabs(pl.area[ip]-hc_pt_poly_area(poly+i)) > aerr)
	aerr = fabs(pl.area[ip]-hc_pt_poly_area(poly+i));
      abg -= hc_pt_poly_area(poly+i);
    }
    ip = hc_pt_code_index(&pl,"BG");
    if(fabs(pl.area[ip]-abg) > aerr)
      aerr = fabs(pl.area[ip]-abg);
    for(ip=0;ip < pl.np;ip++)
      atot += pl.area[ip];
    printf("polygons %i (%s, radii %.3g",npoly,(trial%2)?("star"):("convex"),
	   rad[0]/PIOVERONEEIGHTY);
    for(i=1;i < npoly;i++)
      printf(", %.3g",rad[i]/PIOVERONEEIGHTY);
    printf(" deg): %6i points checked, %i wrong, area diff %.1e, sum - 4 pi %.1e\n",
	   nchecked,bad,aerr,atot-4.0*HC_PI);
    if(bad || (aerr > HC_PT_TOL_AREA) || (fabs(atot-4.0*HC_PI) > HC_PT_TOL_AREA))
      nfail++;
    for(i=0;i < npoly;i++)
      free(poly[i].v);
    hc_plates_free(&pl);
    hc_plates_free_segments(seg,nseg);
  }
  return nfail;
}
/*

  real boundaries

*/
static int hc_pt_file(char *file, int nrot, double dx, hc_boolean verbose)
{
  struct hc_pseg *seg,*rseg;
  struct hc_plates pl,pr;
  int nseg,nlat,nlon,*id,nn,nm,i,irot,k,ip,bad,nfail,jr;
  double *lat,rot[9],dmax,x[3],y[3],t0,t1,lon,la;
  clock_t c0;

  nfail = 0;
  hc_plates_read_segments(file,&seg,&nseg,verbose);
  c0 = clock();
  hc_plates_init(&pl);
  hc_plates_build(&pl,seg,nseg,file,verbose);
  t0 = (double)(clock()-c0)/CLOCKS_PER_SEC;
  nlat = (int)(180.0/dx + 0.5);
  nlon = (int)(360.0/dx + 0.5);
  lat = (double *)malloc(sizeof(double)*nlat);
  id = (int *)malloc(sizeof(int)*nlat*nlon);
  for(i=0;i < nlat;i++)
    lat[i] = -90.0 + (i+0.5)*dx;
  c0 = clock();
  hc_plates_rasterize(&pl,nlat,lat,nlon,0.5*dx,dx,id,&nn,&nm);
  t1 = (double)(clock()-c0)/CLOCKS_PER_SEC;
  printf("%s: %i plates, %i rings, setup %.3f s; %g deg grid (%i points) in %.3f s: %i in no plate, %i in several\n",
	 file,pl.np,pl.nring,t0,dx,nlat*nlon,t1,nn,nm);
  if(nn || nm)
    nfail++;
  /* adversarial: grid longitudes on the reference meridian */
  hc_plates_rasterize(&pl,nlat,lat,nlon,pl.lonref,dx,id,&nn,&nm);
  printf("   grid starting at the reference meridian %g: %i in no plate, %i in several\n",
	 pl.lonref,nn,nm);
  if(nn || nm)
    nfail++;
  for(irot=0;irot < nrot;irot++){
    hc_pt_randrot(rot);
    rseg = hc_pt_rotsegs(seg,nseg,rot);
    hc_plates_init(&pr);
    hc_plates_build(&pr,rseg,nseg,"rotated",FALSE);
    dmax = 0.0;
    for(ip=0;ip < pl.np;ip++){
      jr = hc_pt_code_index(&pr,pl.code[ip]);
      if(fabs(pl.area[ip]-pr.area[jr]) > dmax)
	dmax = fabs(pl.area[ip]-pr.area[jr]);
    }
    bad = 0;
    for(k=0;k < 2000;k++){
      hc_pt_randvec(x);
      hc_pt_rotate(rot,x,y);
      hc_pt_x2lonlat(x,&lon,&la);
      ip = hc_pt_locate(&pl,x);
      jr = hc_pt_locate(&pr,y);
      if((ip < 0)||(jr < 0)||(strcmp(pl.code[ip],pr.code[jr]) != 0))
	bad++;
    }
    hc_plates_rasterize(&pr,nlat,lat,nlon,0.5*dx,dx,id,&nn,&nm);
    printf("   rotation %2i: max area diff %.1e sr, %i of 2000 random points differ, grid: %i in no plate, %i in several\n",
	   irot+1,dmax,bad,nn,nm);
    if((dmax > HC_PT_TOL_AREA)||bad||nn||nm)
      nfail++;
    hc_plates_free(&pr);
    hc_plates_free_segments(rseg,nseg);
  }
  free(lat);
  free(id);
  hc_plates_free(&pl);
  hc_plates_free_segments(seg,nseg);
  return nfail;
}
/* an edge of the written boundaries, end points sorted */
struct hc_pt_edge{
  double a[3],b[3];
};
/* lexicographic comparison of two vectors */
static int hc_pt_vcmp(const double *a, const double *b)
{
  int i;

  for(i=0;i < 3;i++){
    if(a[i] < b[i])
      return -1;
    if(a[i] > b[i])
      return 1;
  }
  return 0;
}
/* qsort comparison of edges by their end points */
static int hc_pt_edge_cmp(const void *p, const void *q)
{
  const struct hc_pt_edge *e1 = (const struct hc_pt_edge *)p;
  const struct hc_pt_edge *e2 = (const struct hc_pt_edge *)q;
  int c;

  c = hc_pt_vcmp(e1->a,e2->a);
  return (c)?(c):(hc_pt_vcmp(e1->b,e2->b));
}
/*

  check the plate boundaries written by hc_plates_write_boundaries: each
  edge must separate two different plates (probed on both sides of its
  midpoint), no edge may be written twice, and the total length must
  equal the total length of the common boundaries of the plates (after
  merging), which follows from the segments

*/
static int hc_pt_bound(char *file, char *merge, double amin)
{
  struct hc_plates pl;
  struct hc_pt_edge *e;
  FILE *in;
  char line[HC_CHAR_LENGTH],tmpf[] = "hc_plates_test_boundaries.gmt";
  double lon,lat,x[3],prev[3],m[3],n[3],p1[3],p2[3],len,ladj,eps;
  int i,j,have,ne,nemax,nbad,ndup,id1,id2,nfail;

  hc_plates_init(&pl);
  hc_plates_read(file,&pl,FALSE);
  if(merge && strcmp(merge,"-"))
    hc_plates_merge(&pl,merge,FALSE);
  if(amin > 0)
    hc_plates_merge_small(&pl,amin,FALSE);
  if(!pl.adj){
    fprintf(stderr,"hc_pt_bound: needs boundary segment input\n");
    return 1;
  }
  hc_plates_write_boundaries(&pl,tmpf);
  in = fopen(tmpf,"r");
  if(!in){
    fprintf(stderr,"hc_pt_bound: cannot read %s\n",tmpf);
    return 1;
  }
  eps = 1e-6;			/* probe distance [rad], above the
				   rounding of the written coordinates */
  nemax = 1000;
  e = (struct hc_pt_edge *)malloc(sizeof(struct hc_pt_edge)*nemax);
  have = ne = nbad = 0;
  len = 0.0;
  while(fgets(line,HC_CHAR_LENGTH,in)){
    if(line[0] == '#')
      continue;
    if(line[0] == '>'){
      have = 0;
      continue;
    }
    if(sscanf(line,"%lf %lf",&lon,&lat) != 2)
      continue;
    hc_plates_lonlat2x(lon,lat,x);
    if(have){
      for(i=0;i < 3;i++)
	m[i] = prev[i] + x[i];
      hc_pt_normalize(m);
      hc_pt_cross(prev,x,n);
      hc_pt_normalize(n);
      for(i=0;i < 3;i++){
	p1[i] = m[i] + eps*n[i];
	p2[i] = m[i] - eps*n[i];
      }
      hc_pt_normalize(p1);
      hc_pt_normalize(p2);
      id1 = hc_pt_locate(&pl,p1);
      id2 = hc_pt_locate(&pl,p2);
      if((id1 < 0)||(id2 < 0)||(id1 == id2)){
	nbad++;
	if(nbad <= 5)
	  fprintf(stderr,"hc_pt_bound: edge at %g %g separates plates %s and %s\n",lon,lat,
		  (id1 >= 0)?(pl.code[id1]):("none"),(id2 >= 0)?(pl.code[id2]):("none"));
      }
      len += acos(fmin(1.0,hc_pt_dot(prev,x)))/PIOVERONEEIGHTY;
      if(ne == nemax){
	nemax *= 2;
	e = (struct hc_pt_edge *)realloc(e,sizeof(struct hc_pt_edge)*nemax);
      }
      if(hc_pt_vcmp(prev,x) <= 0){
	memcpy(e[ne].a,prev,3*sizeof(double));
	memcpy(e[ne].b,x,3*sizeof(double));
      }else{
	memcpy(e[ne].a,x,3*sizeof(double));
	memcpy(e[ne].b,prev,3*sizeof(double));
      }
      ne++;
    }
    memcpy(prev,x,3*sizeof(double));
    have = 1;
  }
  fclose(in);
  remove(tmpf);
  qsort(e,ne,sizeof(struct hc_pt_edge),hc_pt_edge_cmp);
  for(i=ndup=0;i < ne-1;i++)
    if(hc_pt_edge_cmp((e+i),(e+i+1)) == 0)
      ndup++;
  ladj = 0.0;
  for(i=0;i < pl.np;i++)
    for(j=i+1;j < pl.np;j++)
      ladj += pl.adj[i*pl.np+j];
  nfail = (nbad > 0)||(ndup > 0)||(fabs(len-ladj) > 1e-6*ladj);
  printf("%s: %i plates, %i boundary edges: %i not between two plates, %i written twice, length %.6f vs %.6f deg %s\n",
	 file,pl.np,ne,nbad,ndup,len,ladj,(nfail)?("FAILED"):("ok"));
  free(e);
  hc_plates_free(&pl);
  return nfail;
}
/* usage message */
static void hc_pt_usage(char *name)
{
  fprintf(stderr,"usage: %s synth [ntrial, 20] [seed, 1]\n",name);
  fprintf(stderr,"       %s file boundaries [nrot, 10] [dx, 0.1] [seed, 1]\n",name);
  fprintf(stderr,"       %s locate boundaries < lon lat ...\n",name);
  fprintf(stderr,"       %s bound boundaries [merge list A:B,.. or -] [amin, 0]\n",name);
  exit(-1);
}
/* run the test selected on the command line, exit status: number of
   failed tests */
int main(int argc, char **argv)
{
  int nfail,ntrial,nrot,seed,i,id,nn,nm;
  double dx,lon,lat;
  struct hc_plates pl;

  nfail = 0;
  if(argc < 2)
    hc_pt_usage(argv[0]);
  if(strcmp(argv[1],"synth") == 0){
    ntrial = (argc > 2)?(atoi(argv[2])):(20);
    seed = (argc > 3)?(atoi(argv[3])):(1);
    hc_pt_debug = (argc > 4)?(atoi(argv[4])):(0);
    for(i=0;i < seed;i++)
      hc_pt_rand();
    nfail += hc_pt_synth_gc(ntrial);
    nfail += hc_pt_synth_poly(ntrial);
  }else if((strcmp(argv[1],"file") == 0)&&(argc > 2)){
    nrot = (argc > 3)?(atoi(argv[3])):(10);
    dx = (argc > 4)?(atof(argv[4])):(0.1);
    seed = (argc > 5)?(atoi(argv[5])):(1);
    for(i=0;i < seed;i++)
      hc_pt_rand();
    nfail += hc_pt_file(argv[2],nrot,dx,TRUE);
  }else if((strcmp(argv[1],"bound") == 0)&&(argc > 2)){
    nfail += hc_pt_bound(argv[2],(argc > 3)?(argv[3]):(NULL),(argc > 4)?(atof(argv[4])):(0.0));
  }else if((strcmp(argv[1],"locate") == 0)&&(argc > 2)){
    hc_plates_init(&pl);
    hc_plates_read(argv[2],&pl,FALSE);
    while(scanf("%lf %lf",&lon,&lat) == 2){
      hc_plates_rasterize(&pl,1,&lat,1,lon,1.0,&id,&nn,&nm);
      printf("%g %g %s\n",lon,lat,(id >= 0)?(pl.code[id]):("none"));
    }
    hc_plates_free(&pl);
  }else{
    hc_pt_usage(argv[0]);
  }
  printf("%s: %i failed\n",argv[0],nfail);
  return nfail;
}
