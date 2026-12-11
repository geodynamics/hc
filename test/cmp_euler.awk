#
# compare the Euler vectors of two hc -plates runs (plate_euler.dat:
# code area wx wy wz ...), matched by plate code: checks that
#
#    w_2 = f R_z(alpha) w_1
#
# with a scale factor f and a rotation by alpha [deg] about the z axis,
# relative to the largest |w_2|, and that both runs have the same plates
#
# usage: awk -f cmp_euler.awk -v f=1 -v alpha=0 -v tol=1e-6 euler_1 euler_2
#
BEGIN{
    if(f == "")
	f = 1;
    if(alpha == "")
	alpha = 0;
    if(tol == "")
	tol = 1e-6;
    a = alpha*atan2(0,-1)/180;
    ca = cos(a);
    sa = sin(a);
}
FNR == NR{
    if(!/^#/){
	n1++;
	wx[$1] = $3;
	wy[$1] = $4;
	wz[$1] = $5;
    }
    next;
}
!/^#/{
    n2++;
    if(!($1 in wx)){
	nmiss++;
	next;
    }
    ex = f*(ca*wx[$1] - sa*wy[$1]);
    ey = f*(sa*wx[$1] + ca*wy[$1]);
    ez = f*wz[$1];
    d = sqrt(($3-ex)^2 + ($4-ey)^2 + ($5-ez)^2);
    w = sqrt($3*$3 + $4*$4 + $5*$5);
    if(d > dmax)
	dmax = d;
    if(w > wmax)
	wmax = w;
}
END{
    if(wmax > 0)
	rel = dmax/wmax;
    else
	rel = dmax;
    printf("max |f R w_1 - w_2| / max |w_2| = %.1e ",rel);
    bad = (n1 != n2)||(nmiss > 0)||(n1 == 0)||(rel > tol);
    if(bad)
	printf("(%i and %i plates, %i not matched, tol %g) ",n1,n2,nmiss,tol);
    exit bad;
}
