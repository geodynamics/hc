/*

  default input file names. the data files were moved to
  example_data/ in 11/2026, so the defaults assume that hc is run
  from the main hc directory, as does the default PREM file
  (prem/prem.dat, see hc_init.c)

*/
#define HC_VISC_FILE "example_data/visc.dat" /*
				    viscosity structure 
				 */
#define HC_DENS_SH_FILE "example_data/dens.sh.dat" /*
					 spherical haronics density
					 anomalies
				       */
#define HC_PVEL_FILE "example_data/pvel.sh.dat" /*
				      plate velocities, poloidal and
				      toroidal part
				    
				   */
#define HC_SOLOUT_FILE_ASCII  "sol.dat" /* solution output files */
#define HC_SOLOUT_FILE_BINARY "sol.bin" 

#define HC_SPATIAL_SOLOUT_FILE  "ssol" /* spatial solution output
					  files, those will ahave stuff
					  appended like 5.bin */


#define HC_TORSOL_FILE "tsol.dat" /* toroidal solutions 1 and 2 as
				     f(l,r) */

#define HC_POLSOL_FILE "psol.dat"



#define HC_LAYER_OUT_FILE "vdepth.dat" /* depth [km] output */
#define HC_GEOID_FILE "geoid.ab" /* geoid output file */

#define HC_GEOID_REF_FILE "example_data/geoid_ref.ab" /* geoid reference */

#define HC_DTOPO_REF_FILE "dtopo.ab" /* dynatic topography reference */

#define HC_GEOID_KERNEL_FILE "geoidk.dat" /* geoid kernel file */
#define HC_RTRAC_SURF_KERNEL_FILE "rtrack_surf.dat" /* surface radial
						       traction kernel
						       file */
#define HC_RTRAC_CMB_KERNEL_FILE "rtrack_cmb.dat" /* CMB radial
						     traction kernel file */
