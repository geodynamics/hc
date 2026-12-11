#
# transform plate boundary segments in NUVEL format (number of
# segments, then for each segment the two plate codes, the number of
# points, and the points as lat lon), for tests of hc -plates
#
# mode (several may be combined, e.g. rev_order):
#   rev     reverse the point order of every other segment and swap
#           its plate codes
#   order   reverse the order of the segments
#   lon180  longitudes in -180 ... 180 instead of 0 ... 360
#   dup     duplicate the first and last point of each segment
# alpha:    add alpha [deg] to all longitudes (rotation about z)
#
# usage: awk -f plate_segments.awk -v mode=rev_order -v alpha=0 nuvel.segments
#
NR == 1{
    nseg = $1;
    next;
}
NF == 2 && $1 ~ /[A-Za-z]/{
    k++;
    code1[k] = $1;
    code2[k] = $2;
    np[k] = 0;
    next;
}
NF == 1{
    next;
}
{
    np[k]++;
    lat[k,np[k]] = $1;
    lon[k,np[k]] = $2;
}
END{
    print(nseg);
    for(kk=1;kk <= nseg;kk++){
	if(mode ~ /order/)
	    s = nseg + 1 - kk;
	else
	    s = kk;
	r = ((mode ~ /rev/)&&(s % 2 == 1));
	if(r)
	    print(code2[s],code1[s]);
	else
	    print(code1[s],code2[s]);
	n = np[s];
	print(n + ((mode ~ /dup/)?(2):(0)));
	for(i=1;i <= n;i++){
	    if(r)
		j = n + 1 - i;
	    else
		j = i;
	    lo = lon[s,j] + alpha;
	    while(lo >= 360)
		lo -= 360;
	    while(lo < 0)
		lo += 360;
	    if((mode ~ /lon180/)&&(lo > 180))
		lo -= 360;
	    printf("%s %.10f\n",lat[s,j],lo);
	    if((mode ~ /dup/)&&((i == 1)||(i == n)))
		printf("%s %.10f\n",lat[s,j],lo);
	}
    }
}
