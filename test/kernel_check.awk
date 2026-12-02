# consistency check of the kernels written by hc -pk (see
# src/hc_kernel.c): reconstruct the geoid and the radial tractions at
# the surface and the CMB of a density model from the kernels and the
# scaled density field, and compare with hc's direct solution for the
# same model and boundary conditions
#
# usage:
#
# gawk -f kernel_check.awk -v tol=1e-6 [-v R=6371008.7714] \
#      geoidk.dat rtrack_surf.dat rtrack_cmb.dat \
#      dscaled.sol.dat geoid.ab rtrac.sol.dat
#
# the last three files are from a run with -rtrac -ascii (dscaled is
# written by default). R has to be the Earth radius hc uses (from the
# PREM file, printed with -pk -v). error measure for each field: max
# |kernel - direct| / max |direct| over all coefficients (l >= 2 for
# the geoid, l >= 1 for the tractions). exit status 0 if all errors
# are <= tol
#
BEGIN{
  if(tol == "")
    tol = 1e-6;
  if(R == "")
    R = 6371008.7714;
  G = 6.6742e-11;
  g = 10.0;
  pi = 3.14159265358979324;
  nfile = 0;
}
FNR == 1{
  nfile++;
  remain = 0;
  nblock = 0;
}
# kernel files: number of layers and lmax, then depth, thickness [km],
# K(l=1...lmax) for each layer from the bottom up
nfile <= 3{
  if(FNR == 1){
    n = $1;
    lmax = $2;
    next;
  }
  i = FNR - 1;
  dr[i] = $2 * 1000.0;
  for(l=1;l <= lmax;l++)
    k[nfile,i,l] = $(l+2);
  next;
}
# spherical harmonic files written by hc: per layer a header (lmax,
# layer, depth, number of layers, number of expansions, type) and
# (lmax+1)(lmax+2)/2 lines with A and B for each expansion
{
  if(remain == 0){
    nblock++;
    nexp = $5;
    remain = ($1 + 1) * ($1 + 2) / 2;
    ilm = 0;
    next;
  }
  ilm++;
  remain--;
  if(nfile == 4){
    # density [g/cm^3] at output layer nblock-1; density layers are
    # output layers 1...n
    if((nblock >= 2) && (nblock <= n + 1)){
      rho[nblock-1,ilm,0] = $1 * 1000.0;
      rho[nblock-1,ilm,1] = $2 * 1000.0;
    }
  }else if(nfile == 5){
    geo[ilm,0] = $1;
    geo[ilm,1] = $2;
  }else if(nfile == 6){
    # radial component of the tractions [MPa], first block is the CMB,
    # the last the surface
    if(nblock == 1){
      cmb[ilm,0] = $1 * 1e6;
      cmb[ilm,1] = $2 * 1e6;
    }
    srf[nblock,ilm,0] = $1 * 1e6;
    srf[nblock,ilm,1] = $2 * 1e6;
    nlast = nblock;
  }
}
END{
  ilm = 0;
  for(l=0;l <= lmax;l++){
    for(m=0;m <= l;m++){
      ilm++;
      if(l == 0)
	continue;
      for(ab=0;ab < 2;ab++){
	sn = 0;
	ss = 0;
	sc = 0;
	for(i=1;i <= n;i++){
	  w = rho[i,ilm,ab] * dr[i];
	  sn += k[1,i,l] * w;
	  ss += k[2,i,l] * w;
	  sc += k[3,i,l] * w;
	}
	ss *= g;
	sc *= g;
	update(3,ss,srf[nlast,ilm,ab]);
	update(4,sc,cmb[ilm,ab]);
	if(l >= 2){
	  sn *= 4.0 * pi * G * R / ((2.0 * l + 1.0) * g);
	  update(2,sn,geo[ilm,ab]);
	}
      }
    }
  }
  fail = 0;
  split("x geoid surface_rtrac cmb_rtrac",name," ");
  for(j=2;j <= 4;j++){
    e = (amax[j] > 0) ? dmax[j] / amax[j] : 1;
    printf("%s: %.3e ",name[j],e);
    if(e > tol)
      fail = 1;
  }
  if(fail){
    printf("(tol %.1e) FAILED\n",tol);
    exit(1);
  }else{
    printf("(tol %.1e) ok\n",tol);
  }
}
function update(j,rec,dir,  d,a){
  d = rec - dir;
  if(d < 0)
    d = -d;
  a = (dir < 0) ? -dir : dir;
  if(d > dmax[j])
    dmax[j] = d;
  if(a > amax[j])
    amax[j] = a;
}
