#
# rotate a density model in the short (Becker & Boschi) format by alpha
# [deg] about the z axis, f'(phi) = f(phi - alpha), i.e. for the real
# expansion A cos(m phi) + B sin(m phi)
#
#    A' = A cos(m alpha) - B sin(m alpha)
#    B' = A sin(m alpha) + B cos(m alpha)
#
# format: number of layers, then for each layer the depth, lmax, and
# the coefficients A B for l = 0 ... lmax, m = 0 ... l
#
# usage: awk -f rotate_dens_z.awk -v alpha=45 model.ab > rotated.ab
#
{
    for(i=1;i <= NF;i++){
	ntok++;
	tok[ntok] = $i;
    }
}
END{
    a = alpha*atan2(0,-1)/180;
    k = 1;
    nset = tok[k++];
    print(nset);
    for(s=0;s < nset;s++){
	print(tok[k++]);		# depth
	lmax = tok[k++];
	print(lmax);
	for(l=0;l <= lmax;l++){
	    for(m=0;m <= l;m++){
		ca = tok[k++];
		cb = tok[k++];
		printf("%.10e %.10e\n",ca*cos(m*a)-cb*sin(m*a),ca*sin(m*a)+cb*cos(m*a));
	    }
	}
    }
}
