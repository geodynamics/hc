#!/bin/bash
#
# regression tests for hc, using only the data in example_data/
#
# usage: ./run_test.sh [bindir] [mode] [tol]
#
#   bindir: directory with the hc binaries (../bin)
#   mode:   compare (default): compare with stored reference output
#           create: (re)write the reference output
#   tol:    relative tolerance for the comparison (1e-6)
#   extra:  additional options passed to hc and hc_visc_scan for all
#           runs ("")
#
# the reference output was generated with the original propagator
# matrix solver (-solver 0) at lmax = 31, where it is accurate. "make
# test" runs the suite with "-solver 0" and with "-solver 1" (the
# multiple shooting solver, default since 11/2026), the two agree to
# ~1e-9 relative. the -cbckl kludge test is only run for -solver 0,
# since the multiple shooting solver ignores -cbckl.
#
bindir=${1-../bin}
mode=${2-compare}
tol=${3-1e-6}
extra=${4-""}

# absolute paths, since the runs take place in a temporary directory
bindir=`cd $bindir; pwd`
here=`pwd`
hc=$bindir/hc
scan=$bindir/hc_visc_scan
data=$here/../example_data
prem=$here/../prem/prem.dat
ref=reference
tmp=tmp.$$
if command -v gawk > /dev/null 2>&1;then
    awk=gawk
else
    awk=awk
fi
awkcmp="$awk -f $here/cmp_ab.awk -v tol=$tol"
extract=$bindir/hc_extract_sh_layer

common="-dens $data/smean.31.m.ab -dshs -vf $data/visc.sh08 -prem $prem $extra"

mkdir -p $tmp $ref
nfail=0
ntest=0

# compare or store one output file
#
# $1: case name, $2: file produced in $tmp, $3: file name in $ref
check(){
    name=$1
    out=$tmp/$2
    rfile=$ref/$3
    ((ntest=ntest+1))
    # remove trailing white space (keeps the reference files clean)
    sed 's/[[:space:]]*$//' $out > $out.tmp
    mv $out.tmp $out
    if [ $mode = create ];then
	cp $out $rfile
	echo "$name: stored $rfile"
    else
	if [ ! -s $rfile ];then
	    echo "$name: reference $rfile missing"
	    ((nfail=nfail+1))
	elif [ ! -s $out ];then
	    echo "$name: output $out missing"
	    ((nfail=nfail+1))
	else
	    printf "%-28s %-14s " $name $3
	    if ! $awkcmp $rfile $out;then
		((nfail=nfail+1))
	    fi
	fi
    fi
}
# kernel values only (without the depth and thickness columns, which
# would otherwise dominate the relative error measure of cmp_ab)
kernel_values(){
    $awk 'NR==1{print;next}{$1="";$2="";print}' $1 > $1.val
}
# extract layers 2 (above CMB), 12 and 22 (surface) in r and pol/tor
# mode from a binary solution file $1 into $1.l.dat
extract_layers(){
    rm -f $1.l.dat
    for layer in 2 12 22;do
	$extract $1 $layer 3 >> $1.l.dat 2> /dev/null
    done
}

cd $tmp
#
# 1) free slip, velocities and geoid at all layers
#
$hc $common -fs -ag > /dev/null 2>&1
extract_layers vel.sol.bin
cd ..
check free_slip        vel.sol.bin.l.dat  fs.vel.sol.dat
check free_slip        geoid.ab     fs.geoid.ab
#
# 2) free slip, radial tractions
#
cd $tmp; rm -f *
$hc $common -fs -rtrac > /dev/null 2>&1
extract_layers rtrac.sol.bin
cd ..
check free_slip_rtrac  rtrac.sol.bin.l.dat fs.rtrac.sol.dat
#
# 3) no slip
#
cd $tmp; rm -f *
$hc $common -ns > /dev/null 2>&1
extract_layers vel.sol.bin
cd ..
check no_slip          vel.sol.bin.l.dat  ns.vel.sol.dat
check no_slip          geoid.ab     ns.geoid.ab
#
# 4) prescribed plate velocities, with and without density anomalies
#
cd $tmp; rm -f *
$hc $common -pvel $data/pvel.sh.dat > /dev/null 2>&1
extract_layers vel.sol.bin
cd ..
check plate_vel        vel.sol.bin.l.dat  pv.vel.sol.dat
check plate_vel        geoid.ab     pv.geoid.ab
cd $tmp; rm -f *
$hc $common -pvel $data/pvel.sh.dat -ds 0 -rtrac > /dev/null 2>&1
extract_layers rtrac.sol.bin
cd ..
check plate_vel_only_rtrac rtrac.sol.bin.l.dat pvo.rtrac.sol.dat
#
# 5) depth dependent density scaling, mean density instead of PREM
#
cd $tmp; rm -f *
$hc $common -fs -dsf $here/scale.2.dat -dnp > /dev/null 2>&1
extract_layers vel.sol.bin
cd ..
check dens_scale_file  vel.sol.bin.l.dat  dsf.vel.sol.dat
check dens_scale_file  geoid.ab     dsf.geoid.ab
#
# 6) geoid and radial traction kernels (-pk), and their consistency
#    with the direct solution: the geoid and radial tractions
#    reconstructed from the kernels and the scaled density field have
#    to match hc's solution for the same model (no reference needed)
#
cd $tmp; rm -f *
$hc $common -fs -pk > /dev/null 2>&1
for k in geoidk rtrack_surf rtrack_cmb;do
    kernel_values $k.dat
done
cd ..
check kernels_geoid    geoidk.dat.val      kernel.geoidk.dat
check kernels_surf     rtrack_surf.dat.val kernel.rtrack_surf.dat
check kernels_cmb      rtrack_cmb.dat.val  kernel.rtrack_cmb.dat
for bc in -fs -ns;do
    cd $tmp; rm -f *
    $hc $common $bc -pk > /dev/null 2>&1
    $hc $common $bc -rtrac -ascii > /dev/null 2>&1
    printf "%-28s %-14s " kernel_consistency_$bc kernels
    if ! $awk -f $here/kernel_check.awk -v tol=1e-6 geoidk.dat rtrack_surf.dat \
	rtrack_cmb.dat dscaled.sol.dat geoid.ab rtrac.sol.dat;then
	((nfail=nfail+1))
    fi
    ((ntest=ntest+1))
    cd ..
done
#
# 7) CMB solver kludge (only applies to the propagator matrix solver,
#    the multiple shooting solver ignores -cbckl)
#
if [ "`echo $extra | grep -c 'solver 0'`" -eq 1 ];then
    cd $tmp; rm -f *
    $hc $common -fs -cbckl 15 -ascii > /dev/null 2>&1
    head -1500 vel.sol.dat > vel.sol.head.dat	# first few layers only
    cd ..
    check cmb_kludge       geoid.ab     kludge.geoid.ab
    check cmb_kludge_ascii vel.sol.head.dat  kludge.vel.sol.dat
fi
#
# 8) viscosity scan, two layers, coarse
#
cd $tmp; rm -f *
$scan -gref $data/geoid_ref.ab -dens $data/smean.31.m.ab -dshs -prem $prem \
      -vs_n 2 -vs_dv 1 -vs_em 1 $extra > scan.dat 2> /dev/null
cd ..
check visc_scan        scan.dat     scan.dat
#
# 9) consistency: inserting a viscosity layer boundary without a
#    viscosity change must not change the solution (no reference
#    needed)
#
cd $tmp; rm -f *
$awk '{print($0);if(NR==3)print($1+0.01,$2)}' $data/visc.sh08 > visc.split
$hc $common -fs > /dev/null 2>&1
mv geoid.ab geoid.orig.ab
$hc -dens $data/smean.31.m.ab -dshs -vf visc.split -prem $prem -fs $extra > /dev/null 2>&1
printf "%-28s %-14s " visc_layer_split geoid.ab
if ! $awkcmp geoid.orig.ab geoid.ab;then
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
cd ..
#
# 10) same for a synthetic lmax = 127 density model with the
#     multiple shooting solver, which has to be stable at high degrees
#     (the propagator solver gives order unity differences here)
#
cd $tmp; rm -f *
$awk '{print($0);if(NR==3)print($1+0.01,$2)}' $data/visc.sh08 > visc.split
$awk -v L=127 -f $here/gen_synth_dens.awk > dens.ab
$hc -dens dens.ab -dshs -vf $data/visc.sh08 -prem $prem -fs -solver 1 > /dev/null 2>&1
mv geoid.ab geoid.orig.ab
$hc -dens dens.ab -dshs -vf visc.split -prem $prem -fs -solver 1 > /dev/null 2>&1
printf "%-28s %-14s " ms_layer_split_l127 geoid.ab
if ! $awk -f $here/cmp_ab.awk -v tol=1e-8 geoid.orig.ab geoid.ab;then
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
cd ..
#
# 11) as 10, with prescribed random plate velocities up to lmax = 127,
#     which also tests the toroidal solution at high degrees
#
cd $tmp; rm -f *
$awk '{print($0);if(NR==3)print($1+0.01,$2)}' $data/visc.sh08 > visc.split
$awk -v L=127 -f $here/gen_synth_dens.awk > dens.ab
$awk -v L=127 -f $here/gen_synth_pvel.awk > pvel.ab
$hc -dens dens.ab -dshs -vf $data/visc.sh08 -prem $prem -pvel pvel.ab -ascii -solver 1 > /dev/null 2>&1
mv vel.sol.dat vel.sol.orig.dat
$hc -dens dens.ab -dshs -vf visc.split -prem $prem -pvel pvel.ab -ascii -solver 1 > /dev/null 2>&1
printf "%-28s %-14s " ms_pvel_layer_split_l127 vel.sol.dat
if ! $awk -f $here/cmp_ab.awk -v tol=1e-8 vel.sol.orig.dat vel.sol.dat;then
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
cd ..
#
# 12) plate motions from the torque balance (-plates), NUVEL plate
#     boundaries with JDF merged into its neighbor, observed velocities
#     from pvel.sh.dat; a coarser integration grid (-plg 127) for
#     speed. Euler vectors against the reference, then consistency
#     checks (no reference needed), and equivalence of -pmin and
#     -pmerge for the same merge
#
#
# geometry first (hc_plates_test, see src/hc_plates_test.c): synthetic
# plate geometries with exactly known answers, and the partition, area
# and rotation invariance tests for the NUVEL boundaries
#
cd $tmp; rm -f *
printf "%-28s %-14s " plates_geometry_synth synthetic
if $bindir/hc_plates_test synth 20 1 > geom.log 2>&1;then
    echo "`grep -c 'points checked' geom.log` trials ok"
else
    echo FAILED; grep -v " 0 wrong" geom.log | head -5
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
printf "%-28s %-14s " plates_geometry_nuvel nuvel.segments
if $bindir/hc_plates_test file $data/nuvel.segments 3 0.25 > geom.log 2>&1;then
    echo "ok"
else
    echo FAILED; head -5 geom.log
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
# the same boundaries in R. O'Connell's format (header line, segment
# headers, left and right plate codes)
$awk 'NR==1{print "NUVEL boundaries";print $1;next}NF==2 && $1 ~ /[A-Z]/{k++;print "segment",k;print $1,$2;next}{print}' \
    $data/nuvel.segments > nuvel.oconnell
printf "%-28s %-14s " plates_geometry_oconnell nuvel.oconnell
if $bindir/hc_plates_test file nuvel.oconnell 1 0.5 > geom.log 2>&1 && \
    [ "`grep -c "O'Connell style" geom.log`" -eq 1 ];then
    echo "ok"
else
    echo FAILED; head -5 geom.log
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
cd ..
pcommon="$common -pvel $data/pvel.sh.dat -plates $data/nuvel.segments -plg 127"
cd $tmp; rm -f *
$hc $pcommon -pmin 0.01 > /dev/null 2>&1
$awk '!/^#/{print($2,$3,$4,$5,$9,$10,$11)}' plate_euler.dat > plate_euler.val
cd ..
check plates_euler     plate_euler.val  plates.euler.dat
cd $tmp
printf "%-28s %-14s " plates_consistency plates
if ! $awk -f $here/plates_check.awk -v tol=1e-4 plate_euler.dat plate_torques.dat \
    plate_pmat.dat pvel_plates.ab;then
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
mv plate_euler.dat plate_euler.pmin.dat
$hc $pcommon -pmerge JDF:PAC > /dev/null 2>&1
printf "%-28s %-14s " plates_merge plate_euler.dat
if ! $awk -f $here/cmp_ab.awk -v tol=1e-12 plate_euler.pmin.dat plate_euler.dat;then
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
#
# plate boundaries as written to plate_boundaries.gmt: each edge must
# separate two plates, none may be written twice, and the total length
# must be that of the common boundaries from the segments (in PB2002, the
# Molucca Sea plate has zero width over 1.6 deg, where its boundaries
# with Bird's Head and Sunda coincide; those are written once, so the
# exact length check uses the merged geometry)
#
for b in "nuvel.segments -" "nuvel.segments JDF:PAC" "PB2002_boundaries.dig - 0.05";do
    set -- $b
    printf "%-28s %-14s " plates_boundaries "$1 $2 $3"
    if $bindir/hc_plates_test bound $data/$1 $2 $3 > bnd.log 2>&1;then
	echo ok
    else
	echo FAILED; head -3 bnd.log
	((nfail=nfail+1))
    fi
    ((ntest=ntest+1))
done
#
# observed Euler vectors (-pobs): NUVEL-1A, given relative to the
# Pacific, is moved into the no net rotation frame of the geometry;
# giving the result again must not change it, and observations equal
# to the predictions must fit exactly. Then the plate id grid: every
# plate present, cell areas close to the plate areas
#
ocommon="$common -plates $data/nuvel.segments -pmerge JDF:PAC -plg 127 -pdx 1"
$hc $ocommon -pobs $data/nuvel1a_rotvec.dat > /dev/null 2>&1
$awk '!/^#/{print($1,$9,$10,$11)}' plate_euler.dat > obs.nnr
$awk '!/^#/{print($1,$3,$4,$5)}' plate_euler.dat > obs.pred
mv plate_ids.dat plate_ids.nuvel
nr1=`$awk '/net rotation/{gsub("[()]","");print($(NF-1))}' plate_fit.dat`
$hc $ocommon -pobs obs.nnr > /dev/null 2>&1
nr2=`$awk '/net rotation/{gsub("[()]","");print($(NF-1))}' plate_fit.dat`
printf "%-28s %-14s " plates_obs_nnr nuvel1a
if $awk -v nr1=$nr1 -v nr2=$nr2 'NR==FNR{w[$1]=$2" "$3" "$4;next}
    !/^#/{split(w[$1],a);for(i=1;i<=3;i++){d=a[i]-$(8+i);if(d<0)d=-d;if(d>m)m=d}}
    END{printf("net rotation %g then %g deg/Myr, max change %.1e ",nr1,nr2,m);
	exit !((nr1 > 0.5)&&(nr2 < 1e-6)&&(m < 1e-6))}' obs.nnr plate_euler.dat;then
    echo ok
else
    echo FAILED
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
$hc $ocommon -pobs obs.pred > /dev/null 2>&1
printf "%-28s %-14s " plates_obs_fit identity
if $awk '!/^#/{printf("nobs %i r rw VR VRw rv VRv %s %s %s %s %s %s ",$1,$3,$4,$5,$6,$7,$8);
	for(i=3;i<=8;i++)if(($i-1)^2 > 1e-8)bad=1} END{exit bad}' plate_fit.dat;then
    echo ok
else
    echo FAILED
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
# -pfmin: plates smaller than 0.01 sr (Juan de Fuca) are left out of the
# fit; r, rw, VR, VRw recomputed from plate_euler.dat
$hc $common -plates $data/nuvel.segments -plg 127 -pdx 1 -pobs $data/nuvel1a_rotvec.dat \
    -pfmin 0.01 > /dev/null 2>&1
printf "%-28s %-14s " plates_obs_pfmin plate_fit.dat
if $awk 'NR==FNR{if(!/^#/){n=$1;r=$3;rw=$4;vr=$5;vrw=$6};next}
    !/^#/ && ($2 >= 0.01){m++;for(i=0;i<3;i++){a=$(9+i);b=$(3+i);w=$2;
	sab+=a*b;saa+=a*a;sbb+=b*b;swab+=w*a*b;swaa+=w*a*a;swbb+=w*b*b;
	d+=(a-b)^2;wd+=w*(a-b)^2}}
    END{r2=sab/sqrt(saa*sbb);rw2=swab/sqrt(swaa*swbb);vr2=1-d/saa;vrw2=1-wd/swaa;
	printf("nobs %i (%i), r %.4f (%.4f) rw %.4f (%.4f) ",n,m,r,r2,rw,rw2);
	exit !((n==m)&&(n==13)&&((r-r2)^2<1e-8)&&((rw-rw2)^2<1e-8)&&((vr-vr2)^2<1e-8)&&((vrw-vrw2)^2<1e-8))}' \
    plate_fit.dat plate_euler.dat;then
    echo ok
else
    echo FAILED
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
printf "%-28s %-14s " plates_ids plate_ids.dat
if $awk 'BEGIN{d=1;r=atan2(1,1)/45}
    /^# *[0-9]+ /{a[$2]=$4;n++;next} /^#/{next}
    {if(($3 < 1)||($3 > n))bad++;s[$3]+=(sin(($2+d/2)*r)-sin(($2-d/2)*r))*d*r}
    END{for(i=1;i<=n;i++){x=s[i]-a[i];if(x<0)x=-x;if(x>m)m=x;t+=s[i]}
	printf("%i plates, %i bad ids, max area difference %.1e sr ",n,bad,m);
	exit (bad>0)||(m > 6e-3)||((t-16*atan2(1,1))^2 > 1e-16)}' plate_ids.nuvel;then
    echo ok
else
    echo FAILED
    ((nfail=nfail+1))
fi
((ntest=ntest+1))
cd ..

rm -rf $tmp
if [ $mode = compare ];then
    echo "$ntest tests, $nfail failed"
    exit $nfail
fi
