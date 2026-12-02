# generate a synthetic plate velocity model (poloidal and toroidal
# coefficients) in the format of example_data/pvel.sh.dat: random
# coefficients with power decreasing with degree. used by run_test.sh
#
# usage: gawk -v L=127 -f gen_synth_pvel.awk > pvel.ab
#
BEGIN{
  srand(3);
  print L,0,0,1,2,0;
  for(l=0;l <= L;l++){
    for(m=0;m <= l;m++){
      s = (l > 0) ? 5.0/(l*sqrt(2*l+1)) : 0;
      ap = (2*rand()-1)*s;
      bp = (m > 0) ? (2*rand()-1)*s : 0.0;
      at = (2*rand()-1)*s;
      bt = (m > 0) ? (2*rand()-1)*s : 0.0;
      printf("%.8e %.8e %.8e %.8e\n",ap,bp,at,bt);
    }
  }
}
