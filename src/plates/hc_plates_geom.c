#include "hc.h"
/*

  PLATE GEOMETRY FOR THE PLATE MOTION COMPUTATION (see hc_plates.c)

  Written by Claude (Anthropic) in collaboration with Thorsten Becker
  (thwbecker@post.harvard.edu), December 2026.

  Reads plate boundaries, assembles a closed outline (ring) for each
  plate, and assigns plate indices to grid points.

  Input formats (detected from the file):

  1) NUVEL style boundary segments: first line the number of segments,
  then for each segment a line with the two plate codes, a line with
  the number of points, and the points as "lat lon" [deg].

  2) R. O'Connell's boundary files (as read by his plvel2sh/pltgrid): a
  header line, the number of segments, then for each segment a header
  line, a line with the codes of the plates on the left and right of
  the direction of digitization, the number of points, and the points
  as "lat lon" [deg].

  3) Bird (2003) .dig files: for each segment a header line starting with
  the plate code(s), points as "lon,lat" [deg], and a line starting
  with "***" at the end of the segment. A header with two codes
  separated by -, / or \ (e.g. AF-AN, as in PB2002_boundaries.dig) is
  a boundary segment, a single code (as in PB2002_plates.dig) is a
  closed plate outline. The PB2002 files (example_data/) are from
  Bird, P. (2003), An updated digital model of plate boundaries,
  Geochem. Geophys. Geosyst., 4(3), 1027, doi:10.1029/2001GC000252,
  distributed by P. Bird at http://peterbird.name/oldFTP/PB2002/ (see
  example_data/README.md).

  All formats may have Unix or DOS (CR LF) line endings.

  Geometry: consecutive points are connected by great circle arcs, and
  all computations are done with unit vectors, without approximations:

  - end points of the boundary segments that agree within
  HC_PLATE_CHAIN_TOL are snapped to common nodes, so that neighboring
  plates use identical vertices, and the segments of each plate are
  chained into closed rings (several rings for plates with holes or
  several parts)

  - each arc is split at its latitude extremum, if that lies inside, into
  sub-arcs that are monotone in z, so that each crosses a latitude
  circle at most once; sub-arcs are set up in a canonical direction,
  so that the two plates sharing an arc compute identical crossings

  - the plate side of the rings: for boundary segment input, each segment
  is traversed in opposite directions by the rings of the two plates
  it separates when all rings have their plate on the left; this
  orientation is propagated over all rings, and the global sign is
  fixed by requiring that the plate areas add up to 4 pi. For closed
  outline input, the plate is taken as the smaller side of each ring.

  - a reference half meridian is chosen away from all vertices, and a
  reference point Q on it in the largest gap between its crossings
  with the boundaries, so Q is not on a boundary (the poles may be,
  e.g. for boundaries along meridians)

  - plate areas and whether a plate contains Q follow from sums of signed
  spherical triangle areas (Van Oosterom and Strackee 1983) of the
  oriented rings with -Q as apex, which equal the plate area minus 4 pi
  if the plate contains Q; a second reference point is used as a check

  - grid points are assigned by latitude scanlines: the crossings of the
  monotone sub-arcs with the latitude circle are computed analytically,
  with half open intervals at the end points; the state at the
  reference meridian follows from whether the plate contains Q and the
  parity of the ring crossings along that meridian between Q and the
  latitude. The rings of a plate are combined with the even-odd rule.

  - merging plates (-pmerge, -pmin) assigns the rings of a plate to the
  plate it is merged into; the boundaries are written as used, without
  those between merged plates (hc_plates_write_boundaries)

  - for exactly two plates, both orientations give a total area of 4 pi;
  the convention of R. O'Connell's boundary files is then used, i.e.
  the plate named first in a segment is on the left of its direction
  of digitization (the NUVEL and PB2002 boundary files follow it, see
  the verbose output)

*/
#define HC_PLATE_CHAIN_TOL 0.01	/* end point snapping tolerance [deg] */

/*

  initialize a plate structure

*/
void hc_plates_init(struct hc_plates *pl)
{
  memset(pl,0,sizeof(struct hc_plates));
  pl->dx = HC_PLATE_DX_DEFAULT;
  pl->ztrac = HC_PLATE_ZTRAC_DEFAULT;
  pl->lmax_grid = HC_PLATE_LMAX_GRID_DEFAULT;
}
/*

  great circle distance [deg]

*/
double hc_plates_gcdist(double lon1, double lat1, double lon2, double lat2)
{
  double a[3],b[3],c[3];

  hc_plates_lonlat2x(lon1,lat1,a);
  hc_plates_lonlat2x(lon2,lat2,b);
  c[0] = a[1]*b[2] - a[2]*b[1];
  c[1] = a[2]*b[0] - a[0]*b[2];
  c[2] = a[0]*b[1] - a[1]*b[0];
  return atan2(sqrt(c[0]*c[0]+c[1]*c[1]+c[2]*c[2]),a[0]*b[0]+a[1]*b[1]+a[2]*b[2])/PIOVERONEEIGHTY;
}
/*

  unit vector from lon, lat [deg]

*/
void hc_plates_lonlat2x(double lon, double lat, double *x)
{
  x[0] = cos(lat*PIOVERONEEIGHTY)*cos(lon*PIOVERONEEIGHTY);
  x[1] = cos(lat*PIOVERONEEIGHTY)*sin(lon*PIOVERONEEIGHTY);
  x[2] = sin(lat*PIOVERONEEIGHTY);
}
static double hc_plates_dot(double *a, double *b)
{
  return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}
static void hc_plates_xprod(double *a, double *b, double *c)
{
  c[0] = a[1]*b[2] - a[2]*b[1];
  c[1] = a[2]*b[0] - a[0]*b[2];
  c[2] = a[0]*b[1] - a[1]*b[0];
}
/*

  signed area of the spherical triangle p, a, b (Van Oosterom and
  Strackee, 1983), positive if counterclockwise seen from outside

*/
double hc_plates_tri_area(double *p, double *a, double *b)
{
  double c[3];

  hc_plates_xprod(a,b,c);
  return 2.0*atan2(hc_plates_dot(p,c),
		   1.0 + hc_plates_dot(p,a) + hc_plates_dot(a,b) + hc_plates_dot(b,p));
}
/*

  add a point to a segment

*/
static void hc_plates_seg_add(struct hc_pseg *seg, double lon, double lat)
{
  seg->lon = (double *)realloc(seg->lon,sizeof(double)*(seg->n+1));
  seg->lat = (double *)realloc(seg->lat,sizeof(double)*(seg->n+1));
  if((!seg->lon)||(!seg->lat))
    HC_MEMERROR("hc_plates_seg_add");
  seg->lon[seg->n] = fmod(lon+720.0,360.0);
  seg->lat[seg->n] = lat;
  seg->n++;
}
/*

  new, empty segment at the end of the list

*/
static struct hc_pseg *hc_plates_seg_new(struct hc_pseg **seg, int *nseg)
{
  *seg = (struct hc_pseg *)realloc(*seg,sizeof(struct hc_pseg)*(*nseg+1));
  if(!*seg)
    HC_MEMERROR("hc_plates_seg_new");
  memset((*seg+*nseg),0,sizeof(struct hc_pseg));
  *nseg += 1;
  return (*seg + *nseg - 1);
}
/*

  copy the first len characters of code as a plate code; codes longer
  than HC_PLATE_CODE_LEN are an error rather than being truncated, since
  truncation could merge different plates

*/
static void hc_plates_set_code(char *dest, char *code, int len,
			       char *filename)
{
  if((len < 1)||(len > HC_PLATE_CODE_LEN)){
    fprintf(stderr,"hc_plates: %s: plate code %.*s has %i characters, allowed are 1 to %i\n",
	    filename,len,code,len,HC_PLATE_CODE_LEN);
    exit(-1);
  }
  memcpy(dest,code,len);
  dest[len] = 0;
}
/*

  read NUVEL style segments

*/
static void hc_plates_read_nuvel(FILE *in, struct hc_pseg **seg, int *nseg,
				 char *filename)
{
  int ntot,i,k,n;
  double lon,lat;
  char a[HC_CHAR_LENGTH],b[HC_CHAR_LENGTH];
  struct hc_pseg *s;

  if(fscanf(in,"%i",&ntot) != 1)
    HC_ERROR("hc_plates_read_nuvel","read error, number of segments");
  for(i=0;i < ntot;i++){
    if(fscanf(in,"%s %s %i",a,b,&n) != 3){
      fprintf(stderr,"hc_plates_read_nuvel: %s: read error at segment %i\n",
	      filename,i+1);
      exit(-1);
    }
    s = hc_plates_seg_new(seg,nseg);
    hc_plates_set_code(s->a,a,strlen(a),filename);
    hc_plates_set_code(s->b,b,strlen(b),filename);
    for(k=0;k < n;k++){
      if(fscanf(in,"%lf %lf",&lat,&lon) != 2){
	fprintf(stderr,"hc_plates_read_nuvel: %s: read error in segment %i\n",
		filename,i+1);
	exit(-1);
      }
      hc_plates_seg_add(s,lon,lat);
    }
  }
}
/*

  read R. O'Connell style segments: header, number of segments, then
  per segment a header line, the left and right plate codes, the number
  of points, and the points as lat lon

*/
static void hc_plates_read_rick(FILE *in, struct hc_pseg **seg, int *nseg,
				char *filename)
{
  char line[HC_CHAR_LENGTH],a[HC_CHAR_LENGTH],b[HC_CHAR_LENGTH];
  int ntot,i,k,n;
  double lon,lat;
  struct hc_pseg *s;

  if((!fgets(line,HC_CHAR_LENGTH,in))||(fscanf(in,"%i",&ntot) != 1))
    HC_ERROR("hc_plates_read_rick","read error, header or number of segments");
  if(!fgets(line,HC_CHAR_LENGTH,in))	/* rest of that line */
    HC_ERROR("hc_plates_read_rick","read error");
  for(i=0;i < ntot;i++){
    if((!fgets(line,HC_CHAR_LENGTH,in))||		/* segment header */
       (!fgets(line,HC_CHAR_LENGTH,in))||		/* plate codes */
       (sscanf(line,"%s %s",a,b) != 2)||(fscanf(in,"%i",&n) != 1)){
      fprintf(stderr,"hc_plates_read_rick: %s: read error at segment %i\n",
	      filename,i+1);
      exit(-1);
    }
    s = hc_plates_seg_new(seg,nseg);
    hc_plates_set_code(s->a,a,strlen(a),filename);
    hc_plates_set_code(s->b,b,strlen(b),filename);
    for(k=0;k < n;k++){
      if(fscanf(in,"%lf %lf",&lat,&lon) != 2){
	fprintf(stderr,"hc_plates_read_rick: %s: read error in segment %i\n",
		filename,i+1);
	exit(-1);
      }
      hc_plates_seg_add(s,lon,lat);
    }
    if(!fgets(line,HC_CHAR_LENGTH,in))	/* rest of the last point line */
      line[0] = 0;
  }
}
/*

  read Bird style .dig segments or outlines

*/
static void hc_plates_read_dig(FILE *in, struct hc_pseg **seg, int *nseg,
			       char *filename)
{
  char line[HC_CHAR_LENGTH],code[HC_CHAR_LENGTH];
  struct hc_pseg *s = NULL;
  double lon,lat;
  int len;

  while(fgets(line,HC_CHAR_LENGTH,in)){
    if(sscanf(line,"%s",code) != 1)
      continue;			/* empty line */
    if(strncmp(code,"***",3) == 0){
      s = NULL;			/* end of segment */
      continue;
    }
    if(!s){			/* header */
      s = hc_plates_seg_new(seg,nseg);
      /* the two codes of a boundary segment are separated by the
	 first -, / or \ (e.g. AF-AN), a single code is the closed
	 outline of one plate */
      len = strcspn(code,"-/\\");
      if((len > 0)&&(code[len] != 0)&&(code[len+1] != 0)){
	hc_plates_set_code(s->a,code,len,filename);
	hc_plates_set_code(s->b,(code+len+1),strlen(code+len+1),filename);
      }else{
	hc_plates_set_code(s->a,code,strlen(code),filename);
      }
    }else{
      if(sscanf(line,"%lf,%lf",&lon,&lat) != 2){
	fprintf(stderr,"hc_plates_read_dig: %s: cannot read %s",filename,line);
	exit(-1);
      }
      hc_plates_seg_add(s,lon,lat);
    }
  }
}
/*

  index of a plate code in the list, adding it if needed

*/
static int hc_plates_code_index(struct hc_plates *pl, char *code, hc_boolean add)
{
  int i;

  for(i=0;i < pl->np;i++)
    if(strcmp(pl->code[i],code) == 0)
      return i;
  if(!add)
    return -1;
  pl->code = realloc(pl->code,sizeof(char)*(HC_PLATE_CODE_LEN+1)*(pl->np+1));
  if(!pl->code)
    HC_MEMERROR("hc_plates_code_index");
  memset(pl->code[pl->np],0,HC_PLATE_CODE_LEN+1);
  strncpy(pl->code[pl->np],code,HC_PLATE_CODE_LEN);
  pl->np++;
  return pl->np-1;
}
static int hc_plates_code_cmp(const void *a, const void *b)
{
  return strcmp((const char *)a,(const char *)b);
}
/*

  read boundary segments or outlines from file

*/
void hc_plates_read_segments(char *filename, struct hc_pseg **seg, int *nseg,
			     hc_boolean verbose)
{
  FILE *in;
  char line[HC_CHAR_LENGTH],line2[HC_CHAR_LENGTH],w1[HC_CHAR_LENGTH],
    w2[HC_CHAR_LENGTH];

  *seg = NULL;
  *nseg = 0;
  in = hc_fopen(filename,"r","hc_plates_read_segments","hc");
  /* format from the first two lines */
  line[0] = line2[0] = 0;
  if(!fgets(line,HC_CHAR_LENGTH,in))
    HC_ERROR("hc_plates_read_segments","empty file");
  if(!fgets(line2,HC_CHAR_LENGTH,in))
    line2[0] = 0;
  rewind(in);
  if((sscanf(line,"%s %s",w1,w2) == 1)&&(isdigit((int)w1[0]))){
    hc_plates_read_nuvel(in,seg,nseg,filename);
    if(verbose)
      fprintf(stderr,"hc_plates_read_segments: %i NUVEL style segments from %s\n",*nseg,filename);
  }else if((!strchr(line2,','))&&(sscanf(line2,"%s %s",w1,w2) == 1)&&(isdigit((int)w1[0]))){
    hc_plates_read_rick(in,seg,nseg,filename);
    if(verbose)
      fprintf(stderr,"hc_plates_read_segments: %i O'Connell style segments from %s\n",*nseg,filename);
  }else{
    hc_plates_read_dig(in,seg,nseg,filename);
    if(verbose)
      fprintf(stderr,"hc_plates_read_segments: %i .dig style segments from %s\n",*nseg,filename);
  }
  fclose(in);
}
/*

  free segments

*/
void hc_plates_free_segments(struct hc_pseg *seg, int nseg)
{
  int i;

  for(i=0;i < nseg;i++){
    free(seg[i].lon);
    free(seg[i].lat);
  }
  free(seg);
}
/*

  snap segment end points that agree within HC_PLATE_CHAIN_TOL to common
  nodes (first occurrence), sets n0, n1

*/
static void hc_plates_snap(struct hc_pseg *seg, int nseg)
{
  int i,k,e,nn,found;
  double *nlon,*nlat,lon,lat;

  nlon = (double *)malloc(sizeof(double)*2*nseg);
  nlat = (double *)malloc(sizeof(double)*2*nseg);
  if((!nlon)||(!nlat))
    HC_MEMERROR("hc_plates_snap");
  nn = 0;
  for(i=0;i < nseg;i++){
    for(e=0;e < 2;e++){
      k = (e == 0)?(0):(seg[i].n-1);
      lon = seg[i].lon[k];
      lat = seg[i].lat[k];
      found = -1;
      for(k=0;(found < 0)&&(k < nn);k++)
	if(hc_plates_gcdist(lon,lat,nlon[k],nlat[k]) <= HC_PLATE_CHAIN_TOL)
	  found = k;
      if(found < 0){
	nlon[nn] = lon;
	nlat[nn] = lat;
	found = nn;
	nn++;
      }
      k = (e == 0)?(0):(seg[i].n-1);
      seg[i].lon[k] = nlon[found];
      seg[i].lat[k] = nlat[found];
      if(e == 0)
	seg[i].n0 = found;
      else
	seg[i].n1 = found;
    }
  }
  free(nlon);
  free(nlat);
}
/*

  append the points of segment s (direction dir) to a vertex list in
  unit vectors, skipping the first point if the list is not empty

*/
static void hc_plates_append(struct hc_pseg *s, int dir, int *nv, double **v)
{
  int i,k,i0;
  double lat;

  *v = (double *)realloc(*v,sizeof(double)*3*(*nv + s->n));
  if(!*v)
    HC_MEMERROR("hc_plates_append");
  i0 = (*nv > 0)?(1):(0);
  for(i=i0;i < s->n;i++){
    k = (dir > 0)?(i):(s->n-1-i);
    lat = s->lat[k];
    hc_plates_lonlat2x(s->lon[k],lat,(*v + 3*(*nv)));
    *nv += 1;
  }
}
/*

  new ring for plate ip

*/
static struct hc_plate_ring *hc_plates_new_ring(struct hc_plates *pl, int ip)
{
  struct hc_plate_ring *r;

  pl->ring = (struct hc_plate_ring *)realloc(pl->ring,sizeof(struct hc_plate_ring)*(pl->nring+1));
  pl->ring_plate = (int *)realloc(pl->ring_plate,sizeof(int)*(pl->nring+1));
  if((!pl->ring)||(!pl->ring_plate))
    HC_MEMERROR("hc_plates_new_ring");
  r = pl->ring + pl->nring;
  memset(r,0,sizeof(struct hc_plate_ring));
  r->orient = 1;
  pl->ring_plate[pl->nring] = ip;
  pl->nring++;
  return r;
}
/*

  record the use of segment iseg in direction dir by ring r

*/
static void hc_plates_ring_add_seg(struct hc_plate_ring *r, int iseg, int dir)
{
  r->seg = (int *)realloc(r->seg,sizeof(int)*(r->nseg+1));
  r->dir = (int *)realloc(r->dir,sizeof(int)*(r->nseg+1));
  if((!r->seg)||(!r->dir))
    HC_MEMERROR("hc_plates_ring_add_seg");
  r->seg[r->nseg] = iseg;
  r->dir[r->nseg] = dir;
  r->nseg++;
}
/*

  chain the boundary segments of plate ip into closed rings, using the
  end point nodes

*/
static void hc_plates_chain(struct hc_plates *pl, int ip, struct hc_pseg *seg,
			    int nseg, char *label)
{
  int i,k,nmine,nused,start,node0,node,found,dir;
  int *mine,*used;
  struct hc_plate_ring *r;

  mine = (int *)malloc(sizeof(int)*nseg);
  used = (int *)calloc(nseg,sizeof(int));
  if((!mine)||(!used))
    HC_MEMERROR("hc_plates_chain");
  nmine = 0;
  for(i=0;i < nseg;i++)
    if((seg[i].b[0])&&((strcmp(seg[i].a,pl->code[ip]) == 0)||
		       (strcmp(seg[i].b,pl->code[ip]) == 0)))
      mine[nmine++] = i;
  nused = 0;
  while(nused < nmine){
    for(start=0;used[start];start++)
      ;
    used[start] = 1;
    nused++;
    r = hc_plates_new_ring(pl,ip);
    hc_plates_append((seg+mine[start]),1,&r->nv,&r->v);
    hc_plates_ring_add_seg(r,mine[start],1);
    node0 = seg[mine[start]].n0;
    node = seg[mine[start]].n1;
    while(node != node0){
      found = -1;
      dir = 1;
      for(k=0;(found < 0)&&(k < nmine);k++){
	if(used[k])
	  continue;
	if(seg[mine[k]].n0 == node){
	  found = k;
	  dir = 1;
	}else if(seg[mine[k]].n1 == node){
	  found = k;
	  dir = -1;
	}
      }
      if(found < 0){
	fprintf(stderr,"hc_plates_chain: %s: outline of plate %s does not close\n",
		label,pl->code[ip]);
	exit(-1);
      }
      used[found] = 1;
      nused++;
      hc_plates_append((seg+mine[found]),dir,&r->nv,&r->v);
      hc_plates_ring_add_seg(r,mine[found],dir);
      node = (dir > 0)?(seg[mine[found]].n1):(seg[mine[found]].n0);
    }
  }
  free(mine);
  free(used);
}
/*

  closed outline of plate ip

*/
static void hc_plates_outline_ring(struct hc_plates *pl, int ip, struct hc_pseg *s)
{
  struct hc_plate_ring *r;
  double x[3];

  r = hc_plates_new_ring(pl,ip);
  hc_plates_append(s,1,&r->nv,&r->v);
  hc_plates_lonlat2x(s->lon[0],s->lat[0],x);
  if(hc_plates_dot(x,(r->v+3*(r->nv-1))) < cos(1.0e-9*PIOVERONEEIGHTY)){
    r->v = (double *)realloc(r->v,sizeof(double)*3*(r->nv+1));
    if(!r->v)
      HC_MEMERROR("hc_plates_outline_ring");
    memcpy((r->v+3*r->nv),r->v,sizeof(double)*3); /* close */
    r->nv++;
  }
}
/*

  remove consecutive duplicate vertices, make the ring exactly closed

*/
static void hc_plates_clean_ring(struct hc_plate_ring *r, char *code)
{
  int i,m;

  m = 1;
  for(i=1;i < r->nv;i++){
    if(hc_plates_dot((r->v+3*i),(r->v+3*(m-1))) < 1.0 - 1.0e-15){
      memcpy((r->v+3*m),(r->v+3*i),sizeof(double)*3);
      m++;
    }
  }
  /* last equals first after snapping */
  if(hc_plates_dot((r->v+3*(m-1)),r->v) < 1.0 - 1.0e-15){
    fprintf(stderr,"hc_plates_clean_ring: ring of plate %s not closed\n",code);
    exit(-1);
  }
  memcpy((r->v+3*(m-1)),r->v,sizeof(double)*3);
  r->nv = m;
  if(r->nv < 4){
    fprintf(stderr,"hc_plates_clean_ring: ring of plate %s has fewer than three vertices\n",code);
    exit(-1);
  }
}
/*

  great circle sub-arcs of a ring, monotone in z, canonical direction;
  per sub-arc: start s[3], unit tangent u[3], length l, and z(t) = R
  cos(t - phi) for t in [0,l], z at start and end

*/
static void hc_plates_add_subarc(struct hc_plate_ring *r, double *a, double *t,
				 double l, double rr, double phi, double t0,
				 double zs, double ze)
{
  double *p;
  int i;

  r->arc = (double *)realloc(r->arc,sizeof(double)*HC_PLATE_ARC_NV*(r->narc+1));
  if(!r->arc)
    HC_MEMERROR("hc_plates_add_subarc");
  p = r->arc + HC_PLATE_ARC_NV*r->narc;
  for(i=0;i < 3;i++){
    p[i] = a[i]*cos(t0) + t[i]*sin(t0);	/* start */
    p[3+i] = -a[i]*sin(t0) + t[i]*cos(t0); /* tangent */
  }
  p[6] = l;
  p[7] = rr;
  p[8] = phi - t0;
  /* z at start and end: exactly the vertex values (or the shared value
     at a split point), so that the half open crossing rule is
     consistent for the two arcs meeting at a vertex */
  p[9] = zs;
  p[10] = ze;
  r->narc++;
}
static void hc_plates_ring_arcs(struct hc_plate_ring *r, char *code)
{
  int i,k;
  double *a,*b,c[3],n[3],t[3],s,len,rr,phi,te[2],tsplit,zsplit;

  r->narc = 0;
  r->arc = NULL;
  for(i=0;i < r->nv-1;i++){
    a = r->v + 3*i;
    b = r->v + 3*(i+1);
    /* canonical direction */
    if((a[0] > b[0])||((a[0] == b[0])&&((a[1] > b[1])||((a[1] == b[1])&&(a[2] > b[2]))))){
      a = r->v + 3*(i+1);
      b = r->v + 3*i;
    }
    hc_plates_xprod(a,b,c);
    s = sqrt(hc_plates_dot(c,c));
    len = atan2(s,hc_plates_dot(a,b));
    if(len > 179.0*PIOVERONEEIGHTY){
      fprintf(stderr,"hc_plates_ring_arcs: plate %s: consecutive points nearly antipodal\n",code);
      exit(-1);
    }
    for(k=0;k < 3;k++)
      n[k] = c[k]/s;
    hc_plates_xprod(n,a,t);
    rr = sqrt(a[2]*a[2] + t[2]*t[2]);
    phi = atan2(t[2],a[2]);	/* z(t) = rr cos(t - phi) */
    /* extrema of z at t = phi and phi + pi */
    te[0] = fmod(phi + 4.0*HC_PI,2.0*HC_PI);
    te[1] = fmod(phi + 5.0*HC_PI,2.0*HC_PI);
    tsplit = -1.0;
    for(k=0;k < 2;k++)
      if((te[k] > 1.0e-12)&&(te[k] < len - 1.0e-12))
	tsplit = te[k];
    if(tsplit > 0){
      zsplit = rr*cos(tsplit-phi);	/* +rr or -rr */
      hc_plates_add_subarc(r,a,t,tsplit,rr,phi,0.0,a[2],zsplit);
      hc_plates_add_subarc(r,a,t,len-tsplit,rr,phi,tsplit,zsplit,b[2]);
    }else{
      hc_plates_add_subarc(r,a,t,len,rr,phi,0.0,a[2],b[2]);
    }
  }
  r->zmin = 2.0;
  r->zmax = -2.0;
  for(i=0;i < r->narc;i++){
    for(k=9;k <= 10;k++){
      if(r->arc[HC_PLATE_ARC_NV*i+k] < r->zmin)
	r->zmin = r->arc[HC_PLATE_ARC_NV*i+k];
      if(r->arc[HC_PLATE_ARC_NV*i+k] > r->zmax)
	r->zmax = r->arc[HC_PLATE_ARC_NV*i+k];
    }
  }
}
/*

  longitude [deg] where sub-arc p crosses z0 (the caller makes sure that
  it does)

*/
static double hc_plates_subarc_lon(double *p, double z0)
{
  double c,d,cand[2],dist,best,tb,x[3],tt;
  int k,j;

  c = z0/p[7];
  if(c > 1.0)
    c = 1.0;
  if(c < -1.0)
    c = -1.0;
  d = acos(c);
  cand[0] = p[8] + d;
  cand[1] = p[8] - d;
  best = 1e30;
  tb = 0.0;
  for(k=0;k < 2;k++){
    for(j=-2;j <= 2;j++){
      tt = cand[k] + 2.0*HC_PI*j;
      if(tt < 0)
	dist = -tt;
      else if(tt > p[6])
	dist = tt - p[6];
      else
	dist = 0.0;
      if(dist < best){
	best = dist;
	tb = tt;
      }
    }
  }
  if(tb < 0)
    tb = 0.0;
  if(tb > p[6])
    tb = p[6];
  for(k=0;k < 3;k++)
    x[k] = p[k]*cos(tb) + p[3+k]*sin(tb);
  return atan2(x[1],x[0])/PIOVERONEEIGHTY;
}
/*

  reference half meridian away from all vertices, the z of the ring
  crossings with it, sorted, and two reference points q, q2 on it, at the
  middle of the largest and second largest gap between crossings

*/
static void hc_plates_meridian(struct hc_plates *pl, double *q, double *q2)
{
  int i,j,nv,k,nall;
  double *lon,gap,best,m[3],h[3],*a,*b,sa,sb,t,x[3],xn,*all,g1,g2,
    lat1,lat2,best1,best2;
  struct hc_plate_ring *r;

  nv = 0;
  for(i=0;i < pl->nring;i++)
    nv += pl->ring[i].nv;
  lon = (double *)malloc(sizeof(double)*(nv+1));
  if(!lon)
    HC_MEMERROR("hc_plates_meridian");
  k = 0;
  for(i=0;i < pl->nring;i++)
    for(j=0;j < pl->ring[i].nv;j++){
      a = pl->ring[i].v + 3*j;
      lon[k++] = fmod(atan2(a[1],a[0])/PIOVERONEEIGHTY + 360.0,180.0);
    }
  qsort(lon,k,sizeof(double),hc_dbl_cmp);
  /* largest gap, modulo 180 so that the opposite meridian is clear too */
  best = lon[0] + 180.0 - lon[k-1];
  pl->lonref = fmod(lon[k-1] + 0.5*best,180.0);
  for(i=0;i < k-1;i++){
    gap = lon[i+1] - lon[i];
    if(gap > best){
      best = gap;
      pl->lonref = lon[i] + 0.5*gap;
    }
  }
  free(lon);
  m[0] = -sin(pl->lonref*PIOVERONEEIGHTY);
  m[1] = cos(pl->lonref*PIOVERONEEIGHTY);
  m[2] = 0.0;
  h[0] = m[1];
  h[1] = -m[0];
  h[2] = 0.0;
  for(i=0;i < pl->nring;i++){
    r = pl->ring + i;
    r->nmer = 0;
    r->zmer = (double *)malloc(sizeof(double)*(r->nv+1));
    if(!r->zmer)
      HC_MEMERROR("hc_plates_meridian");
    for(j=0;j < r->nv-1;j++){
      a = r->v + 3*j;
      b = r->v + 3*(j+1);
      if((a[0] > b[0])||((a[0] == b[0])&&((a[1] > b[1])||((a[1] == b[1])&&(a[2] > b[2]))))){
	a = r->v + 3*(j+1);	/* canonical direction */
	b = r->v + 3*j;
      }
      sa = hc_plates_dot(a,m);
      sb = hc_plates_dot(b,m);
      if((sa > 0) != (sb > 0)){
	t = sa/(sa-sb);
	for(k=0;k < 3;k++)
	  x[k] = a[k] + t*(b[k]-a[k]);
	xn = sqrt(hc_plates_dot(x,x));
	if(hc_plates_dot(x,h) > 0)
	  r->zmer[r->nmer++] = x[2]/xn;
      }
    }
    qsort(r->zmer,r->nmer,sizeof(double),hc_dbl_cmp);
  }
  /* reference points: largest gaps in latitude along the meridian */
  nall = 2;
  for(i=0;i < pl->nring;i++)
    nall += pl->ring[i].nmer;
  all = (double *)malloc(sizeof(double)*nall);
  if(!all)
    HC_MEMERROR("hc_plates_meridian");
  k = 0;
  all[k++] = -1.0;
  all[k++] = 1.0;
  for(i=0;i < pl->nring;i++)
    for(j=0;j < pl->ring[i].nmer;j++)
      all[k++] = pl->ring[i].zmer[j];
  qsort(all,nall,sizeof(double),hc_dbl_cmp);
  best1 = best2 = -1.0;
  lat1 = lat2 = 0.0;
  for(i=0;i < nall-1;i++){
    g1 = asin(all[i]);
    g2 = asin((all[i+1] > 1.0)?(1.0):(all[i+1]));
    gap = g2 - g1;
    if(gap > best1){
      best2 = best1;
      lat2 = lat1;
      best1 = gap;
      lat1 = 0.5*(g1+g2);
    }else if(gap > best2){
      best2 = gap;
      lat2 = 0.5*(g1+g2);
    }
  }
  if(best2 < 0)			/* no crossings at all: second point in the same gap */
    lat2 = 0.5*(lat1 + asin(1.0));
  free(all);
  pl->zref = sin(lat1);
  hc_plates_lonlat2x(pl->lonref,lat1/PIOVERONEEIGHTY,q);
  hc_plates_lonlat2x(pl->lonref,lat2/PIOVERONEEIGHTY,q2);
}
/*

  signed area sum of ring r with apex p, for the stored vertex order:
  for a ring with the plate on its left, the plate area minus 4 pi if
  the plate contains -p

*/
static double hc_plates_ring_psum(struct hc_plate_ring *r, double *p)
{
  int i;
  double a;

  a = 0.0;
  for(i=0;i < r->nv-1;i++)
    a += hc_plates_tri_area(p,(r->v+3*i),(r->v+3*(i+1)));
  return a;
}
/*

  plate areas and reference point flags from the ring orientations and
  the area sums with apex -Q (aq) and -Q2 (aq2); returns the sum of the
  areas, and the max difference between the two estimates in dmax

*/
static double hc_plates_areas(struct hc_plates *pl, double *aq, double *aq2,
			      double *dmax)
{
  int i,ip;
  double *s1,*s2,atot,a2;

  s1 = (double *)calloc(pl->np,sizeof(double));
  s2 = (double *)calloc(pl->np,sizeof(double));
  if((!s1)||(!s2))
    HC_MEMERROR("hc_plates_areas");
  for(i=0;i < pl->nring;i++){
    ip = pl->ring_plate[i];
    s1[ip] += pl->ring[i].orient*aq[i];
    s2[ip] += pl->ring[i].orient*aq2[i];
  }
  atot = 0.0;
  *dmax = 0.0;
  for(ip=0;ip < pl->np;ip++){
    pl->ref_in[ip] = (s1[ip] < 0)?(1):(0);
    pl->area[ip] = s1[ip] + ((pl->ref_in[ip])?(4.0*HC_PI):(0.0));
    a2 = s2[ip] + ((s2[ip] < 0)?(4.0*HC_PI):(0.0));
    if(fabs(a2-pl->area[ip]) > *dmax)
      *dmax = fabs(a2-pl->area[ip]);
    atot += pl->area[ip];
  }
  free(s1);
  free(s2);
  return atot;
}
/*

  orient the rings so that the plates are on the left: propagation over
  shared segments for segment input, smaller side for closed outlines

*/
static void hc_plates_orient(struct hc_plates *pl, int nseg, double *aq,
			     double *aq2, char *first, char (*first_code)[HC_PLATE_CODE_LEN+1],
			     char *label, hc_boolean verbose)
{
  int i,j,k,s,r1,r2,d1,d2,nq,head,*queue,*user_r,*user_d,*nuser,ia,nleft,nright;
  double atot,al,dmax;

  user_r = (int *)malloc(sizeof(int)*2*nseg);
  user_d = (int *)malloc(sizeof(int)*2*nseg);
  nuser = (int *)calloc(nseg,sizeof(int));
  queue = (int *)malloc(sizeof(int)*pl->nring);
  if((!user_r)||(!user_d)||(!nuser)||(!queue))
    HC_MEMERROR("hc_plates_orient");
  for(i=0;i < pl->nring;i++){
    pl->ring[i].orient = 0;
    for(j=0;j < pl->ring[i].nseg;j++){
      s = pl->ring[i].seg[j];
      if(nuser[s] >= 2){
	fprintf(stderr,"hc_plates_orient: %s: segment %i used more than twice\n",label,s+1);
	exit(-1);
      }
      user_r[2*s+nuser[s]] = i;
      user_d[2*s+nuser[s]] = pl->ring[i].dir[j];
      nuser[s]++;
    }
  }
  for(i=0;i < pl->nring;i++){
    if(pl->ring[i].orient)
      continue;
    if(pl->ring[i].nseg == 0){	/* closed outline: smaller side */
      al = (aq[i] > 0)?(aq[i]):(aq[i]+4.0*HC_PI);
      pl->ring[i].orient = (al < 2.0*HC_PI)?(1):(-1);
      continue;
    }
    pl->ring[i].orient = 1;	/* propagate over shared segments */
    nq = 0;
    head = 0;
    queue[nq++] = i;
    while(head < nq){
      r1 = queue[head++];
      for(j=0;j < pl->ring[r1].nseg;j++){
	s = pl->ring[r1].seg[j];
	if(nuser[s] != 2){
	  fprintf(stderr,"hc_plates_orient: %s: segment %i not used by two plates\n",label,s+1);
	  exit(-1);
	}
	k = (user_r[2*s] == r1)?(1):(0);
	r2 = user_r[2*s+k];
	d1 = user_d[2*s+1-k];
	d2 = user_d[2*s+k];
	if(pl->ring[r2].orient == 0){
	  pl->ring[r2].orient = -pl->ring[r1].orient*d1*d2;
	  queue[nq++] = r2;
	}else if(pl->ring[r2].orient != -pl->ring[r1].orient*d1*d2){
	  fprintf(stderr,"hc_plates_orient: %s: inconsistent boundaries at segment %i\n",label,s+1);
	  exit(-1);
	}
      }
    }
  }
  /* global sign: the plate areas have to add up to 4 pi */
  atot = hc_plates_areas(pl,aq,aq2,&dmax);
  if(fabs(atot/(4.0*HC_PI)-1.0) > 1.0e-6){
    for(i=0;i < pl->nring;i++)
      if(pl->ring[i].nseg)
	pl->ring[i].orient *= -1;
    atot = hc_plates_areas(pl,aq,aq2,&dmax);
  }
  /* two plates: both signs give 4 pi, use the convention of R.
     O'Connell's boundary files (also followed by the NUVEL and
     PB2002 boundaries): the first named plate of a segment is on the
     left of its direction of digitization */
  ia = hc_plates_code_index(pl,first,FALSE);
  if((pl->np == 2)&&(ia >= 0)&&(nseg > 0)){
    for(i=0;i < pl->nring;i++){
      if((pl->ring_plate[i] == ia)&&(pl->ring[i].nseg)&&
	 (strcmp(first_code[pl->ring[i].seg[0]],first) == 0)){
	if(pl->ring[i].orient*pl->ring[i].dir[0] < 0){
	  for(j=0;j < pl->nring;j++)
	    if(pl->ring[j].nseg)
	      pl->ring[j].orient *= -1;
	  atot = hc_plates_areas(pl,aq,aq2,&dmax);
	}
	break;
      }
    }
  }
  if(verbose)
    fprintf(stderr,"hc_plates_orient: %i plates, %i rings, sum of plate areas / 4 pi - 1 = %.2e, check %.1e sr\n",
	    pl->np,pl->nring,atot/(4.0*HC_PI)-1.0,dmax);
  if(verbose && nseg){
    /* is the first named plate of each segment on its left (as in
       R. O'Connell's convention)? the plate of a ring is on the left
       of the segment's direction if orient * dir = 1 */
    nleft = nright = 0;
    for(i=0;i < pl->nring;i++){
      for(j=0;j < pl->ring[i].nseg;j++){
	s = pl->ring[i].seg[j];
	if(strcmp(first_code[s],pl->code[pl->ring_plate[i]]) != 0)
	  continue;
	if(pl->ring[i].orient*pl->ring[i].dir[j] > 0)
	  nleft++;
	else
	  nright++;
      }
    }
    fprintf(stderr,"hc_plates_orient: first named plate on the left of the digitization direction for %i, on the right for %i segments\n",
	    nleft,nright);
  }
  if(fabs(atot/(4.0*HC_PI)-1.0) > 1.0e-6)
    fprintf(stderr,"hc_plates_orient: WARNING: %s: plate areas do not add up to 4 pi\n",label);
  free(user_r);
  free(user_d);
  free(nuser);
  free(queue);
}
/*

  set up the plates from segments: codes, rings, orientation, areas,
  sub-arcs, reference meridian crossings, common boundary lengths

*/
void hc_plates_build(struct hc_plates *pl, struct hc_pseg *seg, int nseg,
		     char *label, hc_boolean verbose)
{
  int i,ip,n,ia,ib;
  double *aq,*aq2,len,q[3],q2[3];
  char (*first_code)[HC_PLATE_CODE_LEN+1];

  /* plate codes, sorted */
  for(i=0;i < nseg;i++){
    hc_plates_code_index(pl,seg[i].a,TRUE);
    if(seg[i].b[0])
      hc_plates_code_index(pl,seg[i].b,TRUE);
  }
  qsort(pl->code,pl->np,sizeof(char)*(HC_PLATE_CODE_LEN+1),hc_plates_code_cmp);
  hc_plates_snap(seg,nseg);
  /* common boundary lengths from the boundary segments */
  pl->adj = NULL;
  for(i=0;i < nseg;i++){
    if(!seg[i].b[0])
      continue;
    if(!pl->adj){
      pl->adj = (double *)calloc(pl->np*pl->np,sizeof(double));
      if(!pl->adj)
	HC_MEMERROR("hc_plates_build");
    }
    ia = hc_plates_code_index(pl,seg[i].a,FALSE);
    ib = hc_plates_code_index(pl,seg[i].b,FALSE);
    for(n=0;n < seg[i].n-1;n++){
      len = hc_plates_gcdist(seg[i].lon[n],seg[i].lat[n],seg[i].lon[n+1],seg[i].lat[n+1]);
      pl->adj[ia*pl->np+ib] += len;
      pl->adj[ib*pl->np+ia] += len;
    }
  }
  /* rings */
  for(ip=0;ip < pl->np;ip++){
    hc_plates_chain(pl,ip,seg,nseg,label);
    for(i=0;i < nseg;i++)
      if((!seg[i].b[0])&&(strcmp(seg[i].a,pl->code[ip]) == 0))
	hc_plates_outline_ring(pl,ip,(seg+i));
  }
  for(i=0;i < pl->nring;i++){
    hc_plates_clean_ring((pl->ring+i),pl->code[pl->ring_plate[i]]);
    hc_plates_ring_arcs((pl->ring+i),pl->code[pl->ring_plate[i]]);
  }
  /* reference meridian and points, orientation, areas */
  hc_plates_meridian(pl,q,q2);
  for(i=0;i < 3;i++){		/* apexes at the antipodes */
    q[i] = -q[i];
    q2[i] = -q2[i];
  }
  pl->area = (double *)malloc(sizeof(double)*pl->np);
  pl->ref_in = (int *)malloc(sizeof(int)*pl->np);
  aq = (double *)malloc(sizeof(double)*pl->nring);
  aq2 = (double *)malloc(sizeof(double)*pl->nring);
  if((!pl->area)||(!pl->ref_in)||(!aq)||(!aq2))
    HC_MEMERROR("hc_plates_build");
  for(i=0;i < pl->nring;i++){
    aq[i] = hc_plates_ring_psum((pl->ring+i),q);
    aq2[i] = hc_plates_ring_psum((pl->ring+i),q2);
  }
  first_code = (char (*)[HC_PLATE_CODE_LEN+1])malloc(sizeof(char)*(HC_PLATE_CODE_LEN+1)*(nseg+1));
  if(!first_code)
    HC_MEMERROR("hc_plates_build");
  for(i=0;i < nseg;i++)
    memcpy(first_code[i],seg[i].a,HC_PLATE_CODE_LEN+1);
  hc_plates_orient(pl,nseg,aq,aq2,(nseg > 0)?(seg[0].a):(""),first_code,label,verbose);
  free(first_code);
  free(aq);
  free(aq2);
}
/*

  read plate boundaries or outlines and set up the plates

*/
void hc_plates_read(char *filename, struct hc_plates *pl, hc_boolean verbose)
{
  struct hc_pseg *seg;
  int nseg;

  hc_plates_read_segments(filename,&seg,&nseg,verbose);
  hc_plates_build(pl,seg,nseg,filename,verbose);
  hc_plates_free_segments(seg,nseg);
}
/*

  merge plates, list is "A:B,C:D" for A into B and C into D; the rings of
  A are assigned to B (they are adjacent, so the even-odd combination
  gives the union), and A is removed from the list

*/
static void hc_plates_merge_pair(struct hc_plates *, int, int, hc_boolean);
void hc_plates_merge(struct hc_plates *pl, char *list, hc_boolean verbose)
{
  char buf[HC_CHAR_LENGTH+1],*pair,*colon,*save = NULL;
  int ia,ib;

  strncpy(buf,list,HC_CHAR_LENGTH);
  buf[HC_CHAR_LENGTH] = 0;
  for(pair=strtok_r(buf,",",&save);pair;pair=strtok_r(NULL,",",&save)){
    colon = strchr(pair,':');
    if(!colon){
      fprintf(stderr,"hc_plates_merge: expected A:B, got %s\n",pair);
      exit(-1);
    }
    *colon = 0;
    ia = hc_plates_code_index(pl,pair,FALSE);
    ib = hc_plates_code_index(pl,(colon+1),FALSE);
    if((ia < 0)||(ib < 0)){
      fprintf(stderr,"hc_plates_merge: plate %s or %s not found\n",pair,colon+1);
      exit(-1);
    }
    hc_plates_merge_pair(pl,ia,ib,verbose);
  }
}
/*

  merge plate ia into plate ib

*/
static void hc_plates_merge_pair(struct hc_plates *pl, int ia, int ib,
				 hc_boolean verbose)
{
  int i,j,n,ni,nj;
  double *adj;

  if(verbose)
    fprintf(stderr,"hc_plates_merge: merging %s (%g sr) into %s\n",pl->code[ia],
	    pl->area[ia],pl->code[ib]);
  pl->area[ib] += pl->area[ia];
  pl->ref_in[ib] ^= pl->ref_in[ia];	/* disjoint: either contains the reference point */
  for(i=0;i < pl->nring;i++)
    if(pl->ring_plate[i] == ia)
      pl->ring_plate[i] = ib;
  n = pl->np;
  if(pl->adj){			/* boundaries of ia now belong to ib */
    for(j=0;j < n;j++){
      pl->adj[ib*n+j] += pl->adj[ia*n+j];
      pl->adj[j*n+ib] += pl->adj[j*n+ia];
    }
    pl->adj[ib*n+ib] = 0.0;
    adj = (double *)malloc(sizeof(double)*(n-1)*(n-1));
    if(!adj)
      HC_MEMERROR("hc_plates_merge_pair");
    for(i=ni=0;i < n;i++){
      if(i == ia)
	continue;
      for(j=nj=0;j < n;j++){
	if(j == ia)
	  continue;
	adj[ni*(n-1)+nj] = pl->adj[i*n+j];
	nj++;
      }
      ni++;
    }
    free(pl->adj);
    pl->adj = adj;
  }
  /* remove plate ia */
  for(i=ia;i < n-1;i++){
    memcpy(pl->code[i],pl->code[i+1],HC_PLATE_CODE_LEN+1);
    pl->area[i] = pl->area[i+1];
    pl->ref_in[i] = pl->ref_in[i+1];
  }
  pl->np--;
  for(i=0;i < pl->nring;i++)
    if(pl->ring_plate[i] > ia)
      pl->ring_plate[i]--;
}
/*

  merge all plates smaller than amin [sr] into the neighbor with the
  longest common boundary, smallest first

*/
void hc_plates_merge_small(struct hc_plates *pl, double amin, hc_boolean verbose)
{
  int i,j,ia,ib;
  double amax;

  if(!pl->adj)
    HC_ERROR("hc_plates_merge_small","-pmin needs boundary segment input (plate neighbors unknown)");
  while(pl->np > 1){
    ia = -1;
    for(i=0;i < pl->np;i++)
      if((pl->area[i] < amin)&&((ia < 0)||(pl->area[i] < pl->area[ia])))
	ia = i;
    if(ia < 0)
      break;
    ib = -1;
    amax = 0.0;
    for(j=0;j < pl->np;j++){
      if((j != ia)&&(pl->adj[ia*pl->np+j] > amax)){
	amax = pl->adj[ia*pl->np+j];
	ib = j;
      }
    }
    if(ib < 0)
      HC_ERROR("hc_plates_merge_small","plate without neighbors");
    hc_plates_merge_pair(pl,ia,ib,verbose);
  }
  if(verbose)
    fprintf(stderr,"hc_plates_merge_small: %i plates of at least %g sr remain\n",pl->np,amin);
}
/* a crossing of a scanline with a plate boundary */
struct hc_plate_cross{
  double t;			/* longitude relative to lonref, [0,360) */
  int ip;			/* plate */
};
/* qsort comparison of crossings by longitude */
static int hc_plates_cross_cmp(const void *a, const void *b)
{
  double x,y;

  x = ((const struct hc_plate_cross *)a)->t;
  y = ((const struct hc_plate_cross *)b)->t;
  if(x < y)
    return -1;
  if(x > y)
    return 1;
  return 0;
}
/* number of entries of the ascending array z[n] larger than z0
   (bisection) */
static int hc_plates_count_above(double *z, int n, double z0)
{
  int lo,hi,mid;

  lo = 0;
  hi = n;
  while(lo < hi){
    mid = (lo+hi)/2;
    if(z[mid] > z0)
      hi = mid;
    else
      lo = mid+1;
  }
  return n - lo;
}
/*

  assign plate indices to grid points on latitudes lat[nlat] [deg] and
  longitudes lon0 + j * dlon, j = 0 ... nlon-1. id[i*nlon+j] is the
  plate index, -1 for points in no plate. returns the number of points
  in no plate and in more than one plate (the first plate is kept); both
  are zero for a consistent partition

  for each row, the crossings of all plates are sorted by longitude
  relative to the reference meridian and merged with the grid points in
  the same order, toggling the state of the plate of each crossing, so
  that every grid point gets exactly the plates whose state is on (a
  point exactly on a boundary goes to one of the two plates, since both
  use the identical crossing value)

*/
void hc_plates_rasterize(struct hc_plates *pl, int nlat, double *lat, int nlon,
			 double lon0, double dlon, int *id, int *nnone,
			 int *nmult)
{
  int i,j,jj,j0,k,ir,ip,nc,ncmax,count,xsum,*state;
  double z0,*tj,tmin,*p;
  struct hc_plate_ring *r;
  struct hc_plate_cross *c;

  ncmax = 1;
  for(ir=0;ir < pl->nring;ir++)
    ncmax += pl->ring[ir].narc;
  c = (struct hc_plate_cross *)malloc(sizeof(struct hc_plate_cross)*ncmax);
  tj = (double *)malloc(sizeof(double)*nlon);
  state = (int *)malloc(sizeof(int)*pl->np);
  if((!c)||(!tj)||(!state))
    HC_MEMERROR("hc_plates_rasterize");
  /* grid longitudes relative to the reference meridian, and the first
     one in that order (the sequence increases with one wrap at most) */
  j0 = 0;
  tmin = 1e30;
  for(j=0;j < nlon;j++){
    tj[j] = fmod(lon0 + j*dlon - pl->lonref + 720.0,360.0);
    if(tj[j] < tmin){
      tmin = tj[j];
      j0 = j;
    }
  }
  *nnone = *nmult = 0;
  for(i=0;i < nlat;i++){
    z0 = sin(lat[i]*PIOVERONEEIGHTY);
    /* states on the reference meridian and crossings of this row */
    for(ip=0;ip < pl->np;ip++)
      state[ip] = pl->ref_in[ip];
    nc = 0;
    for(ir=0;ir < pl->nring;ir++){
      r = pl->ring + ir;
      ip = pl->ring_plate[ir];
      /* parity of the meridian crossings between z0 and the reference point */
      state[ip] ^= ((hc_plates_count_above(r->zmer,r->nmer,z0) +
		     hc_plates_count_above(r->zmer,r->nmer,pl->zref)) & 1);
      if((z0 < r->zmin)||(z0 > r->zmax))
	continue;
      for(k=0;k < r->narc;k++){
	p = r->arc + HC_PLATE_ARC_NV*k;
	if((p[9] <= z0) != (p[10] <= z0)){
	  c[nc].t = fmod(hc_plates_subarc_lon(p,z0) - pl->lonref + 720.0,360.0);
	  c[nc].ip = ip;
	  nc++;
	}
      }
    }
    qsort(c,nc,sizeof(struct hc_plate_cross),hc_plates_cross_cmp);
    count = xsum = 0;
    for(ip=0;ip < pl->np;ip++){
      if(state[ip]){
	count++;
	xsum ^= ip;
      }
    }
    /* merge with the grid points */
    k = 0;
    for(jj=0;jj < nlon;jj++){
      j = (j0 + jj)%nlon;
      while((k < nc)&&(c[k].t <= tj[j])){
	ip = c[k].ip;
	state[ip] ^= 1;
	count += (state[ip])?(1):(-1);
	xsum ^= ip;
	k++;
      }
      if(count == 1){
	id[i*nlon+j] = xsum;
      }else if(count == 0){
	id[i*nlon+j] = -1;
	*nnone += 1;
      }else{
	for(ip=0;!state[ip];ip++)
	  ;
	id[i*nlon+j] = ip;
	*nmult += 1;
      }
    }
  }
  free(c);
  free(tj);
  free(state);
}
/*

  comparison for qsort

*/
int hc_dbl_cmp(const void *a, const void *b)
{
  double x,y;

  x = *((const double *)a);
  y = *((const double *)b);
  if(x < y)
    return -1;
  if(x > y)
    return 1;
  return 0;
}
/*

  free the plate structure

*/
void hc_plates_free(struct hc_plates *pl)
{
  int i;

  for(i=0;i < pl->nring;i++){
    free(pl->ring[i].v);
    free(pl->ring[i].arc);
    free(pl->ring[i].zmer);
    free(pl->ring[i].seg);
    free(pl->ring[i].dir);
  }
  free(pl->ring);
  free(pl->ring_plate);
  free(pl->code);
  free(pl->area);
  free(pl->ref_in);
  free(pl->adj);
  free(pl->gid);
  free(pl->gx);
  free(pl->gw);
  free(pl->rid);
  free(pl->qmat);
  free(pl->tdrive);
  free(pl->pmat);
  free(pl->omega);
  free(pl->sval);
  free(pl->omega_obs);
  free(pl->obs_mask);
  free(pl->lpos);
  free(pl->ucoef);
  if(pl->upvel)
    sh_free_expansion(pl->upvel,6*pl->np);
  if(pl->gexp)
    sh_free_expansion(pl->gexp,2);
}
/*

  unit vector to longitude [0,360) and latitude [deg]

*/
void hc_plates_x2lonlat(double *x, double *lon, double *lat)
{
  double r,z;

  r = sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]);
  z = x[2]/r;
  if(z > 1.0)
    z = 1.0;
  if(z < -1.0)
    z = -1.0;
  *lat = asin(z)/PIOVERONEEIGHTY;
  *lon = atan2(x[1],x[0])/PIOVERONEEIGHTY;
  if(*lon < 0)
    *lon += 360.0;
}
/* an edge of a ring, for finding edges shared by two rings */
struct hc_pedge{
  double a[3],b[3];		/* end points, a < b lexicographically */
  int ring,k;			/* ring and edge index */
};
/* lexicographic comparison of two vectors */
static int hc_plates_vcmp(const double *a, const double *b)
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
static int hc_plates_edge_cmp(const void *p, const void *q)
{
  const struct hc_pedge *e1 = (const struct hc_pedge *)p;
  const struct hc_pedge *e2 = (const struct hc_pedge *)q;
  int c;

  c = hc_plates_vcmp(e1->a,e2->a);
  if(c)
    return c;
  return hc_plates_vcmp(e1->b,e2->b);
}
/*

  write the plate boundaries as used (after snapping and merging) as a
  GMT multiple segment file: lon lat, segment headers "> -Z<id> <code>"
  with the id (row in plate_euler.dat) of one of the adjacent plates. The
  vertices are connected by great circle arcs (the GMT default for
  geographic data). Edges shared by two rings (boundary segment input)
  are written once, edges between two rings of the same plate (merged
  plates) are not written.

*/
void hc_plates_write_boundaries(struct hc_plates *pl, char *filename)
{
  FILE *out;
  struct hc_pedge *e;
  int *off,*keep,ne,i,j,k,r,same,inseg,ip;
  double *va,*vb,lon,lat;

  off = (int *)malloc(sizeof(int)*(pl->nring+1));
  if(!off)
    HC_MEMERROR("hc_plates_write_boundaries");
  ne = 0;
  for(r=0;r < pl->nring;r++){
    off[r] = ne;
    if(pl->ring[r].nv > 1)
      ne += pl->ring[r].nv - 1;
  }
  off[pl->nring] = ne;
  e = (struct hc_pedge *)malloc(sizeof(struct hc_pedge)*(ne+1));
  keep = (int *)calloc(ne+1,sizeof(int));
  if((!e)||(!keep))
    HC_MEMERROR("hc_plates_write_boundaries");
  for(r=0;r < pl->nring;r++){
    for(k=0;k < pl->ring[r].nv-1;k++){
      i = off[r] + k;
      va = pl->ring[r].v + 3*k;
      vb = pl->ring[r].v + 3*(k+1);
      if(hc_plates_vcmp(va,vb) <= 0){
	memcpy(e[i].a,va,3*sizeof(double));
	memcpy(e[i].b,vb,3*sizeof(double));
      }else{
	memcpy(e[i].a,vb,3*sizeof(double));
	memcpy(e[i].b,va,3*sizeof(double));
      }
      e[i].ring = r;
      e[i].k = k;
    }
  }
  qsort(e,ne,sizeof(struct hc_pedge),hc_plates_edge_cmp);
  for(i=0;i < ne;i=j){
    /* group of identical edges */
    for(j=i+1;(j < ne)&&(hc_plates_edge_cmp((e+i),(e+j)) == 0);j++)
      ;
    if(hc_plates_vcmp(e[i].a,e[i].b) == 0)	/* degenerate */
      continue;
    same = 1;
    for(k=i+1;k < j;k++)
      if(pl->ring_plate[e[k].ring] != pl->ring_plate[e[i].ring])
	same = 0;
    if((j - i == 1)||(!same))		/* write once */
      keep[off[e[i].ring]+e[i].k] = 1;
  }
  out = hc_fopen(filename,"w","hc_plates_write_boundaries","hc");
  fprintf(out,"# plate boundaries as used by hc -plates: lon lat [deg], great circle arcs between\n");
  fprintf(out,"# the vertices; segment headers give the id (row in plate_euler.dat) and code of a\n");
  fprintf(out,"# plate on one side\n");
  for(r=0;r < pl->nring;r++){
    ip = pl->ring_plate[r];
    inseg = 0;
    for(k=0;k < pl->ring[r].nv-1;k++){
      if(keep[off[r]+k]){
	if(!inseg){
	  fprintf(out,"> -Z%i %s\n",ip+1,pl->code[ip]);
	  hc_plates_x2lonlat((pl->ring[r].v+3*k),&lon,&lat);
	  fprintf(out,"%.6f %.6f\n",lon,lat);
	  inseg = 1;
	}
	hc_plates_x2lonlat((pl->ring[r].v+3*(k+1)),&lon,&lat);
	fprintf(out,"%.6f %.6f\n",lon,lat);
      }else
	inseg = 0;
    }
  }
  fclose(out);
  free(e);
  free(keep);
  free(off);
}
