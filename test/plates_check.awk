#
# consistency checks of the output of hc -plates
#
# usage: awk -f plates_check.awk -v tol=1e-4 plate_euler.dat plate_torques.dat \
#            plate_pmat.dat pvel_plates.ab
#
# checks (no reference needed):
#   - plate areas add up to 4 pi
#   - the interaction matrix P is symmetric (the velocity expansion and
#     the torque integral use the same projections, and the flow
#     response is diagonal in l and m)
#   - the diagonal of P is negative (drag opposes the motion of a plate)
#   - torque balance: |P w + T_d| / |T_d| small
#   - no net rotation: the l = 1 toroidal coefficients of the predicted
#     velocities (pvel_plates.ab) vanish
#
# precision is limited by the number of digits in the output files
#
# exit status 0 if all checks pass, 1 otherwise
#
BEGIN{
  if(tol == "")
    tol = 1e-4;
  pi = 3.14159265358979324;
  np = nt = nrow = nl = 0;	# counters, also used as subscripts
  area = cmax = nr = 0;
}
FILENAME == ARGV[1] && !/^#/{	# Euler vectors
  np++;
  area += $2;
  for(c=0;c < 3;c++)
    w[3*(np-1)+c] = $(3+c);
}
FILENAME == ARGV[2] && !/^#/{	# driving torques
  nt++;
  for(c=0;c < 3;c++)
    t[3*(nt-1)+c] = $(2+c);
}
FILENAME == ARGV[3] && !/^#/{	# interaction matrix
  for(j=1;j <= NF;j++)
    p[nrow,j-1] = $j;
  nrow++;
}
FILENAME == ARGV[4]{		# predicted velocities, long format
  nl++;
  if(nl > 1){			# coefficients A_pol B_pol A_tor B_tor
    k = nl-2;			# index of (l,m), l = 0, m = 0 first
    for(j=1;j <= 4;j++){
      if(fabs_($j) > cmax)
	cmax = fabs_($j);
    }
    if((k == 1)||(k == 2)){	# l = 1, m = 0 and m = 1
      if(fabs_($3) > nr)
	nr = fabs_($3);
      if(fabs_($4) > nr)
	nr = fabs_($4);
    }
  }
}
END{
  n3 = 3*np;
  fail = 0;
  err = fabs_(area/(4*pi)-1);
  printf("areas %.1e ",err);
  if(err > 1e-3)
    fail = 1;
  pmax = asym = 0;
  for(i=0;i < n3;i++)
    for(j=0;j < n3;j++){
      if(fabs_(p[i,j]) > pmax)
	pmax = fabs_(p[i,j]);
      if(fabs_(p[i,j]-p[j,i]) > asym)
	asym = fabs_(p[i,j]-p[j,i]);
    }
  printf("asym %.1e ",asym/pmax);
  if(asym/pmax > tol)
    fail = 1;
  ndpos = 0;
  for(i=0;i < n3;i++)
    if(p[i,i] >= 0)
      ndpos++;
  printf("diag>=0 %i ",ndpos);
  if(ndpos)
    fail = 1;
  r2 = t2 = 0;
  for(i=0;i < n3;i++){
    s = t[i];
    for(j=0;j < n3;j++)
      s += p[i,j]*w[j];
    r2 += s*s;
    t2 += t[i]*t[i];
  }
  printf("balance %.1e ",sqrt(r2/t2));
  if(sqrt(r2/t2) > tol)
    fail = 1;
  printf("netrot %.1e ",nr/cmax);
  if(nr/cmax > tol)
    fail = 1;
  if(fail){
    printf("FAILED\n");
    exit 1;
  }else{
    printf("ok\n");
    exit 0;
  }
}
function fabs_(x){
  return (x < 0)?(-x):(x);
}
