#
# torques [N m] on the plates of plate_ids.dat (hc -plates) of the
# horizontal tractions t_theta t_phi [MPa] given at the same points
# (cell centers of a dx grid, lon lat t_theta t_phi, e.g. from sh_syn)
# at depth z [km], exerted by the mantle on the plate base (traction
# -sigma_rh), integrated on that grid: for each plate id, Tx Ty Tz
#
# usage: awk -f plate_torques.awk -v dx=0.5 -v z=215.325 -v idfile=plate_ids.dat \
#            plate_ids.dat tractions.dat
#
BEGIN{
    d2r = atan2(0,-1)/180;
    re = 6371.0087714e3;		# Earth radius used by hc [m]
    r = re - z*1e3;
}
FILENAME == idfile{
    if(!/^#/)
	id[sprintf("%.2f %.2f",$1,$2)] = $3;
    next;
}
{
    p = id[sprintf("%.2f %.2f",$1,$2)];
    if(p == ""){
	nmiss++;
	next;
    }
    p += 0;
    lo = $1*d2r;
    la = $2*d2r;
    x = cos(la)*cos(lo);
    y = cos(la)*sin(lo);
    zz = sin(la);
    tx = $3*sin(la)*cos(lo) - $4*sin(lo);	# t_theta e_theta + t_phi e_phi
    ty = $3*sin(la)*sin(lo) + $4*cos(lo);
    tz = -$3*cos(la);
    fac = -r^3*1e6*cos(la)*(dx*d2r)^2;
    tqx[p] += fac*(y*tz - zz*ty);
    tqy[p] += fac*(zz*tx - x*tz);
    tqz[p] += fac*(x*ty - y*tx);
    if(p > np)
	np = p;
}
END{
    if(nmiss)
	printf("plate_torques.awk: %i points without plate id\n",nmiss) > "/dev/stderr";
    for(i=1;i <= np;i++)
	printf("%i %.8e %.8e %.8e\n",i,tqx[i],tqy[i],tqz[i]);
}
