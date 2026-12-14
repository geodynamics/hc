#CFLAGS = -g
#
#
# makefile for experimental Hager & O'Connell routines, including the
# Ricard/Vigny type plate velocity computation (hc -plates, see
# src/hc_plates.c; the earlier hcplates code is in old/hcplates)
#
# see source files for comments and reference to original authors
# 

#
# GMT VERSION: GMT 6 is the default, use 'make GMT=4' for GMT 4
#
ifeq ($(GMT),4)
include Makefile.include_gmt4
else
include Makefile.include
endif
#include Makefile.include_no_gmt
# (or: make all_no_gmt ADD_FLAGS=-DNO_GMT)
#
#
#
#
ifdef ARCH
suffix=/$(ARCH)
endif
ifdef HC_HOME
prefix=$(HC_HOME)/
endif
# object file directory
ODIR = $(prefix)objects$(suffix)
#
# binary directory
BDIR = $(prefix)bin$(suffix)

# include files
#
# all C sources and headers are in $(SDIR), make finds them through
# VPATH, so the rules below can keep referring to the plain file names
#
SDIR = src
# sources are in src/ (solver), src/sh/ (spherical harmonics), src/plates/
# (plate motions), and src/ggrd/ (GMT grid interface)
VPATH = $(SDIR):$(SDIR)/sh:$(SDIR)/plates:$(SDIR)/ggrd
#
OINCS = hc.h hc_filenames.h sh.h hc_constants.h
#
# Healpix stuff, comment out all if not wanted
#
# include flags
#HEAL_INC_DIR = $(HOME)/progs/src/Healpix_1.20/include/
#HEAL_INC_FLAGS = -I$(HEAL_INC_DIR)
#HEAL_LIBS = $(HOME)/progs/lib/$(ARCH)/libchealpix.a \
#		$(HOME)/progs/lib/$(ARCH)/libhealpix.a
#HEAL_LIB_FLAGS = -L/usr/local/src/cfitsio/lib/ -L/opt/cfitsio/lib/
#HEAL_LIBS_LINKLINE = -lchealpix -lhealpix -lcfitsio 
#HEAL_INCS = $(HEAL_INC_DIR)/myhealpix.h $(HEAL_INC_DIR)/chealpix.h 
#HEAL_DEFINES = -DHC_USE_HEALPIX
#
# Rick spherical harmonics stuff
#
#RICK_SRCS = rick_sh.f90 rick_fft.f90 rick_sh_c.c rick_fft_c.c
# new C version
RICK_SRCS = rick_sh_c.c rick_fft_c.c
#RICK_OBJS = $(ODIR)/rick_sh.o $(ODIR)/rick_sh_c.o  $(ODIR)/rick_fft.o $(ODIR)/rick_fft_c.o
#
#
#RICK_DEFINES = -DSH_RICK_DOUBLE_PRECISION 
# if -DNO_RICK_FORTRAN is defined, will only use C routines
RICK_DEFINES =  -DNO_RICK_FORTRAN 

RICK_OBJS = $(ODIR)/rick_sh_c.o $(ODIR)/rick_fft_c.o
RICK_OBJS_DBG = $(ODIR)/rick_sh_c.dbg.o $(ODIR)/rick_fft_c.dbg.o
RICK_INC_FLAGS = -I$(SDIR) -I$(SDIR)/sh -I$(SDIR)/plates -I$(SDIR)/ggrd
RICK_INCS =  sh_rick_ftrn.h  sh_rick.h
RICK_LIB = $(ODIR)/librick.a $(ODIR)/librick.dbg.a

#
# PREM STUFF
#
PREM_SRCS = prem_util.c prem2r.c prem2rp.c prem2dsm.c 
PREM_OBJS = $(ODIR)/prem_util.o
PREM_DBG_OBJS = $(ODIR)/prem_util.dbg.o
# default PREM model file
PREM_DEFINES = -DPREM_MODEL_FILE=\"prem/prem.dat\"
PREM_INCS = prem.h
#
# GMT grd handling, now includes PREM stuff
#
GGRD_SRCS = ggrd_velinterpol.c ggrd_readgrds.c ggrd_grdtrack_util.c sh_exp_ggrd.c 
GGRD_OBJS = $(ODIR)/ggrd_velinterpol.o $(ODIR)/ggrd_readgrds.o \
	$(ODIR)/ggrd_grdtrack_util.o $(ODIR)/sh_exp_ggrd.o $(PREM_OBJS)

GGRD_OBJS_DBG = $(ODIR)/ggrd_velinterpol.dbg.o $(ODIR)/ggrd_readgrds.dbg.o $(ODIR)/ggrd_grdtrack_util.dbg.o 
GGRD_DEFINES = $(GGRD_INC_FLAGS) 
GGRD_LIBS = $(ODIR)/libggrd.a $(ODIR)/libggrd.dfast.a $(ODIR)/libggrd.dbg.a
GGRD_LIBS_LINKLINE = -lggrd $(GGRD_GMT_LIBS)
GGRD_INCS = $(PREM_INCS)  ggrd_grdtrack_util.h ggrd_base.h ggrd_struc.h hc_ggrd_auto_proto.h \
	hc_ggrd_auto_proto_double.h hc_ggrd_auto_proto_float.h

#
# other sources 
O_SOURCES = gaussp.c  print_gauss_lat.c rotvec2vel.c sh_corr.c simple_test.c  \
	spherepack_sh.c test_fft.c sh_test.c sh_power.c sh_model.c shana_sh.c
#
#
# Hager & O'Connell code
#
#
# C sources of subroutines (not main)
#
HC_SOURCES = sh_exp.c sh_model.c hc_init.c hc_solve.c hc_propagator.c \
	hc_polsol.c hc_polsol_ms.c hc_matrix.c hc_kernel.c hc_plates.c hc_plates_geom.c hc_plates_solve.c hc_torsol.c hc_output.c hc_input.c \
	hc_misc.c hc_extract_sh_layer.c  hc_extract_spatial.c hc_visc_scan.c

# all C sources without ggrd
C_SOURCES = $(HC_SOURCES) $(RICK_SRCS) $(O_SOURCES)
#
#
# objects for HC library
#
HC_OBJS = $(ODIR)/sh_exp.o $(ODIR)/sh_model.o $(ODIR)/hc_input.o \
	$(ODIR)/hc_polsol.o $(ODIR)/hc_polsol_ms.o $(ODIR)/hc_matrix.o $(ODIR)/hc_kernel.o $(ODIR)/hc_plates.o $(ODIR)/hc_plates_geom.o $(ODIR)/hc_plates_solve.o $(ODIR)/hc_torsol.o \
	$(ODIR)/hc_misc.o $(ODIR)/hc_init.o $(ODIR)/hc_propagator.o \
	$(ODIR)/hc_output.o $(ODIR)/hc_solve.o 

HC_OBJS_DBG = $(ODIR)/sh_exp.dbg.o $(ODIR)/sh_model.dbg.o $(ODIR)/hc_input.dbg.o \
	$(ODIR)/hc_polsol.dbg.o $(ODIR)/hc_polsol_ms.dbg.o $(ODIR)/hc_matrix.dbg.o $(ODIR)/hc_kernel.dbg.o $(ODIR)/hc_plates.dbg.o $(ODIR)/hc_plates_geom.dbg.o $(ODIR)/hc_plates_solve.dbg.o $(ODIR)/hc_torsol.dbg.o \
	$(ODIR)/hc_misc.dbg.o $(ODIR)/hc_init.dbg.o $(ODIR)/hc_propagator.dbg.o \
	$(ODIR)/hc_output.dbg.o $(ODIR)/hc_solve.dbg.o 

# HC libraries
HC_LIBS = $(ODIR)/libhc.a 
HC_LIBS_DEBUG =  $(ODIR)/libhc.dbg.a

LIB_FLAGS = $(HEAL_LIB_FLAGS) $(RICK_LIB_FLAGS) -L$(ODIR)/

#
INC_FLAGS =  $(HEAL_INC_FLAGS) $(ADD_FLAGS) $(RICK_INC_FLAGS)
#
# includes 
INCS = hc_auto_proto.h hc_auto_proto_double.h hc_auto_proto_float.h $(HEAL_INCS) $(RICK_INCS) $(OINCS)
#
# defines
DEFINES = $(RICK_DEFINES) $(HEAL_DEFINES) 
#
# libraries without ggrd
LIBS = $(HC_LIBS)  $(HEAL_LIBS) $(RICK_LIB)


all: all_no_gmt sh_tools gmt_tools

all_no_gmt: $(ODIR) $(BDIR) libs hc_tools  sh_tools_no_gmt

# sh_syn and sh_ana get linked against the GMT libraries
sh_tools: 	sh_tools_no_gmt $(BDIR)/sh_syn $(BDIR)/sh_ana

sh_tools_no_gmt: 	$(BDIR)/sh_corr $(BDIR)/sh_power \
	 $(BDIR)/sh_extract_layer $(BDIR)/gaussp

hc_tools: $(BDIR)/hc  $(BDIR)/hc_visc_scan $(BDIR)/hc_invert_dtopo \
	$(BDIR)/hc_extract_sh_layer  $(BDIR)/hc_extract_spatial $(BDIR)/hc_plates_test \
	$(BDIR)/sh_legendre_test \
	$(BDIR)/rotvec2vel $(BDIR)/print_gauss_lat

gmt_tools: $(BDIR)/grdgrd2correlation


weird_tools: $(BDIR)/convert_bernhard_dens

libs: $(ODIR) $(BDIR) hc_lib  $(HEAL_LIBS) $(RICK_LIB)

hc_lib: $(HC_LIBS)

ggrd_lib: ggrd_proto $(GGRD_LIBS)  

debug_libs: $(HC_LIBS_DEBUG)

really_all: proto all debug_libs weird_tools $(BDIR)/hc.dbg \
	$(BDIR)/ggrd_test $(BDIR)/grdinttester \
	$(BDIR)/prem2dsm $(BDIR)/prem2r  



# generates the prototype files if missing (remove them to regenerate)
proto: hc_auto_proto_double.h hc_auto_proto_float.h

ggrd_proto: hc_ggrd_auto_proto_double.h hc_ggrd_auto_proto_float.h


$(BDIR)/sh_test: $(LIBS) $(INCS) $(ODIR)/sh_test.o
	$(CC) $(LIB_FLAGS) $(ODIR)/sh_test.o \
		-o $(BDIR)/sh_test -lhc -lrick $(HEAL_LIBS_LINKLINE) -lm $(LDFLAGS)

#
# sh_syn only needs the GMT/ggrd libraries for optional grd output. If
# NO_GMT is set in ADD_FLAGS, it is linked without them and becomes
# part of the all_no_gmt target (its ASCII output is what SEATREE uses)
#
ifneq (,$(findstring NO_GMT,$(ADD_FLAGS)))
SH_SYN_DEPS = $(LIBS) $(INCS) $(PREM_OBJS) $(ODIR)/sh_syn.o
SH_SYN_LIBS = $(PREM_OBJS)
all_no_gmt: $(BDIR)/sh_syn
else
SH_SYN_DEPS = $(LIBS) $(GGRD_LIBS) $(INCS) $(GGRD_INCS) $(ODIR)/sh_syn.o
SH_SYN_LIBS = $(GGRD_LIBS_LINKLINE)
endif

$(BDIR)/sh_syn: $(SH_SYN_DEPS)
	$(CC) $(LIB_FLAGS) $(ODIR)/sh_syn.o \
		-o $(BDIR)/sh_syn -lhc -lrick $(HEAL_LIBS_LINKLINE) $(SH_SYN_LIBS) -lm $(LDFLAGS)

$(BDIR)/sh_corr: $(LIBS) $(INCS) $(ODIR)/sh_corr.o $(PREM_OBJS) 
	$(CC) $(LIB_FLAGS) $(ODIR)/sh_corr.o $(PREM_OBJS) \
		-o $(BDIR)/sh_corr -lhc -lrick $(HEAL_LIBS_LINKLINE) -lm $(LDFLAGS)

$(BDIR)/sh_power: $(LIBS) $(INCS) $(PREM_OBJS)  $(ODIR)/sh_power.o
	$(CC) $(LIB_FLAGS) $(ODIR)/sh_power.o \
		-o $(BDIR)/sh_power $(PREM_OBJS) -lhc -lrick $(HEAL_LIBS_LINKLINE)  -lm $(LDFLAGS)

$(BDIR)/sh_ana: $(LIBS) $(GGRD_LIBS) $(PREM_OBJS) $(INCS) $(GGRD_INCS) $(ODIR)/sh_ana.o
	$(CC) $(LIB_FLAGS) $(ODIR)/sh_ana.o \
		-o $(BDIR)/sh_ana -lhc -lrick $(HEAL_LIBS_LINKLINE) \
		$(GGRD_LIBS_LINKLINE)  -lm $(LDFLAGS)

$(BDIR)/gaussp: $(LIBS) $(INCS) $(PREM_OBJS) $(ODIR)/gaussp.o
	$(CC) $(LIB_FLAGS) $(PREM_OBJS) $(ODIR)/gaussp.o \
		-o $(BDIR)/gaussp -lhc -lrick   -lm $(LDFLAGS)

$(BDIR)/sh_extract_layer: $(LIBS) $(INCS) $(PREM_OBJS) $(ODIR)/sh_extract_layer.o
	$(CC) $(LIB_FLAGS) $(ODIR)/sh_extract_layer.o \
		$(PREM_OBJS) -o $(BDIR)/sh_extract_layer \
	-lhc -lrick $(HEAL_LIBS_LINKLINE)  -lm $(LDFLAGS)

$(BDIR)/print_gauss_lat: print_gauss_lat.c $(PREM_OBJS) 
	$(CC) $(CFLAGS) $(PREM_OBJS) $(SDIR)/sh/print_gauss_lat.c -o $(BDIR)/print_gauss_lat -lm $(INC_FLAGS) \
	$(LIB_FLAGS)   -lrick -lhc $(LDFLAGS) -lm

$(BDIR)/convert_bernhard_dens: convert_bernhard_dens.c
	$(CC) $(CFLAGS) $(SDIR)/convert_bernhard_dens.c $(PREM_OBJS) -o $(BDIR)/convert_bernhard_dens -lm $(INC_FLAGS) \
	$(LIB_FLAGS)   -lrick -lhc $(LDFLAGS)

$(BDIR)/rotvec2vel: rotvec2vel.c $(PREM_OBJS) 
	$(CC) $(CFLAGS) $(INC_FLAGS) $(SDIR)/plates/rotvec2vel.c $(PREM_OBJS)  -o $(BDIR)/rotvec2vel  -lm $(LDFLAGS)

$(BDIR)/prem2dsm: prem2dsm.c $(PREM_OBJS)
	$(CC) $(PREM_DEFINES) $(INC_FLAGS) $(SDIR)/prem2dsm.c $(PREM_OBJS) -o $(BDIR)/prem2dsm -lm  $(LDFLAGS)

$(BDIR)/prem2r: prem2r.c $(PREM_OBJS)
	$(CC)  $(PREM_DEFINES) $(INC_FLAGS) $(SDIR)/prem2r.c $(PREM_OBJS) -o $(BDIR)/prem2r -lm $(LDFLAGS)


$(BDIR)/hc: $(LIBS) $(INCS) $(ODIR)/hc.o $(PREM_OBJS)
	$(CC) $(LIB_FLAGS) $(ODIR)/hc.o -o $(BDIR)/hc \
		-lhc -lrick $(HEAL_LIBS_LINKLINE) $(PREM_OBJS) -lm $(LDFLAGS) 

$(BDIR)/hc_visc_scan: $(LIBS) $(INCS) $(ODIR)/hc_visc_scan.o $(PREM_OBJS) 
	$(CC) $(LIB_FLAGS) $(ODIR)/hc_visc_scan.o -o $(BDIR)/hc_visc_scan \
		-lhc -lrick $(HEAL_LIBS_LINKLINE) $(PREM_OBJS)  -lm $(LDFLAGS) 

$(BDIR)/hc_invert_dtopo: $(LIBS) $(INCS) $(ODIR)/hc_invert_dtopo.o $(PREM_OBJS) 
	$(CC) $(LIB_FLAGS) $(ODIR)/hc_invert_dtopo.o -o $(BDIR)/hc_invert_dtopo \
		-lhc -lrick $(HEAL_LIBS_LINKLINE) $(PREM_OBJS)  \
		 -lm $(LDFLAGS) 

$(BDIR)/hc.dbg: $(LIBS) $(INCS) $(ODIR)/hc.dbg.o $(PREM_OBJS) 
	$(CC) $(LIB_FLAGS) $(ODIR)/hc.dbg.o -o $(BDIR)/hc.dbg \
		$(PREM_OBJS)	-lhc.dbg -lrick.dbg $(HEAL_LIBS_LINKLINE)   \
		 -lm $(LDFLAGS) 



$(BDIR)/test_fft: $(LIBS) $(INCS) $(ODIR)/test_fft.o
	$(CC) $(LIB_FLAGS) $(ODIR)/test_fft.o -o $(BDIR)/test_fft \
		-lhc -lrick $(HEAL_LIBS_LINKLINE) -lm $(LDFLAGS) 

$(BDIR)/ggrd_test: $(LIBS) $(GGRD_LIBS) $(GGRD_INCS) $(INCS) ggrd_test.c
	$(CC) $(LIB_FLAGS) $(INC_FLAGS) $(SDIR)/ggrd/ggrd_test.c -o $(BDIR)/ggrd_test $(GGRD_DEFINES) \
		$(GGRD_LIBS_LINKLINE) -lhc -lrick -lm $(LDFLAGS) 

$(BDIR)/grdinttester: $(GGRD_INCS) $(LIBS) $(GGRD_LIBS) $(INCS) grdinttester.c
	$(CC) $(LIB_FLAGS) $(INC_FLAGS) $(SDIR)/ggrd/grdinttester.c $(GGRD_DEFINES) -o $(BDIR)/grdinttester \
		$(GGRD_LIBS_LINKLINE) -lhc -lrick -lm $(LDFLAGS) 

$(BDIR)/grdgrd2correlation: $(GGRD_INCS) $(LIBS) $(GGRD_LIBS) $(INCS) grdgrd2correlation.c fitxyee_util.c correl_nr_util.c
	$(CC) $(LIB_FLAGS) $(SDIR)/ggrd/grdgrd2correlation.c    $(SDIR)/ggrd/correl_nr_util.c $(INC_FLAGS) $(SDIR)/ggrd/fitxyee_util.c $(GGRD_DEFINES) -o $(BDIR)/grdgrd2correlation \
		$(GGRD_LIBS_LINKLINE) -lhc -lrick -lm $(LDFLAGS) 

# test of the Legendre functions and Gauss points of the Rick routines
$(BDIR)/sh_legendre_test: $(LIBS) $(INCS) $(PREM_OBJS)  $(ODIR)/sh_legendre_test.o
	$(CC) $(LIB_FLAGS) $(ODIR)/sh_legendre_test.o  \
		-o $(BDIR)/sh_legendre_test $(PREM_OBJS) \
		-lhc -lrick $(HEAL_LIBS_LINKLINE)  -lm $(LDFLAGS)

$(BDIR)/hc_plates_test: $(LIBS) $(INCS) $(PREM_OBJS)  $(ODIR)/hc_plates_test.o
	$(CC) $(LIB_FLAGS) $(ODIR)/hc_plates_test.o  \
		-o $(BDIR)/hc_plates_test $(PREM_OBJS) \
		-lhc -lrick $(HEAL_LIBS_LINKLINE)  -lm $(LDFLAGS)

$(BDIR)/hc_extract_sh_layer: $(LIBS) $(INCS) $(PREM_OBJS)  $(ODIR)/hc_extract_sh_layer.o
	$(CC) $(LIB_FLAGS) $(ODIR)/hc_extract_sh_layer.o  \
		-o $(BDIR)/hc_extract_sh_layer $(PREM_OBJS) \
		-lhc -lrick $(HEAL_LIBS_LINKLINE)  -lm $(LDFLAGS) 

$(BDIR)/hc_extract_spatial: $(LIBS) $(INCS) $(PREM_OBJS)  $(ODIR)/hc_extract_spatial.o
	$(CC) $(LIB_FLAGS) $(ODIR)/hc_extract_spatial.o $(PREM_OBJS)  \
		-o $(BDIR)/hc_extract_spatial \
		-lhc -lrick $(HEAL_LIBS_LINKLINE)   -lm $(LDFLAGS) 


#
# C function prototyper, strip out GMT version dependent things, 
# those are handled in other header
#
# the paths of the sources in src/ and its subdirectories
proto_paths = $(foreach f,$(1),$(firstword $(wildcard $(SDIR)/$(f) $(SDIR)/*/$(f))))
# remove main() and the directories in the file name comments
proto_filter = grep -v "void main(" | grep -v "int main(" | sed 's|^/\* .*/\([^/]*\) \*/$$|/* \1 */|'
#
# prototypes, generated with cproto for double (HC_PRECISION=16) and
# float (HC_PRECISION=8) builds; hc_auto_proto.h and
# ggrd/hc_ggrd_auto_proto.h select the version
#
hc_auto_proto_double.h:
	cproto  $(INC_FLAGS) $(DEFINES) -DGENERATE_PROTO -UHC_PRECISION -DHC_PRECISION=16 -f 2 -p \
		$(call proto_paths,$(C_SOURCES)) | $(proto_filter) > $(SDIR)/hc_auto_proto_double.h

hc_auto_proto_float.h:
	cproto  $(INC_FLAGS) $(DEFINES) -DGENERATE_PROTO -UHC_PRECISION -DHC_PRECISION=8 -f 2 -p \
		$(call proto_paths,$(C_SOURCES)) | $(proto_filter) > $(SDIR)/hc_auto_proto_float.h

hc_ggrd_auto_proto_double.h:
	cproto  $(INC_FLAGS) $(GGRD_DEFINES) $(DEFINES) -DGENERATE_PROTO -UHC_PRECISION -DHC_PRECISION=16 -f 2 -p \
		$(call proto_paths,$(GGRD_SRCS)) | $(proto_filter) > $(SDIR)/ggrd/hc_ggrd_auto_proto_double.h

hc_ggrd_auto_proto_float.h:
	cproto  $(INC_FLAGS) $(GGRD_DEFINES) $(DEFINES) -DGENERATE_PROTO -UHC_PRECISION -DHC_PRECISION=8 -f 2 -p \
		$(call proto_paths,$(GGRD_SRCS)) | $(proto_filter) > $(SDIR)/ggrd/hc_ggrd_auto_proto_float.h


$(ODIR):
	mkdir -p $(ODIR);

$(BDIR):
	mkdir -p $(BDIR);

clean:
	rm -f $(ODIR)/*.o  $(ODIR)/*.a $(BDIR)/*

test: all_no_gmt
	cd test; ./run_test.sh $(abspath $(BDIR)) compare 1e-6 "-solver 0"
	cd test; ./run_test.sh $(abspath $(BDIR)) compare 1e-6 "-solver 1"

# single precision build (in objects/float, bin/float) and its tests,
# against the double precision reference with a tolerance of 1e-4
test_float:
	$(MAKE) ARCH=float ADD_FLAGS="$(ADD_FLAGS) -DHC_PRECISION=8" all_no_gmt
	cd test; ./run_test.sh $(abspath $(prefix)bin/float) compare 1e-4 "-solver 0"
	cd test; ./run_test.sh $(abspath $(prefix)bin/float) compare 1e-4 "-solver 1"

test_asan: all_no_gmt
	cd test; ./run_asan.sh


super_clean:
	rm -f $(SDIR)/hc_auto_proto_double.h $(SDIR)/hc_auto_proto_float.h \
		$(SDIR)/ggrd/hc_ggrd_auto_proto_double.h $(SDIR)/ggrd/hc_ggrd_auto_proto_float.h $(ODIR)/*.o  $(ODIR)/*.a $(BDIR)/*
#
# library
#

$(ODIR)/libhc.a: $(HC_OBJS) 
	$(AR) rv $(ODIR)/libhc.a $(HC_OBJS) 
	ranlib $(ODIR)/libhc.a


$(ODIR)/libhc.dbg.a: $(HC_OBJS_DBG)  $(PREM_DBG_OBJS)
	$(AR) rv $(ODIR)/libhc.dbg.a $(HC_OBJS_DBG)  $(PREM_DBG_OBJS)
	ranlib $(ODIR)/libhc.dbg.a


$(ODIR)/librick.a: $(RICK_OBJS)
	$(AR) rv $(ODIR)/librick.a $(RICK_OBJS)
	ranlib $(ODIR)/librick.a


$(ODIR)/librick.dbg.a: $(RICK_OBJS_DBG)
	$(AR) rv $(ODIR)/librick.dbg.a $(RICK_OBJS_DBG)
	ranlib $(ODIR)/librick.dbg.a

$(ODIR)/libggrd.a: $(GGRD_OBJS)
	$(AR) rv $(ODIR)/libggrd.a $(GGRD_OBJS)
	ranlib $(ODIR)/libggrd.a

$(ODIR)/libggrd.dfast.a: $(GGRD_OBJS)
	$(AR) rv $(ODIR)/libggrd.dfast.a $(GGRD_OBJS)
	ranlib $(ODIR)/libggrd.dfast.a


$(ODIR)/libggrd.dbg.a: $(GGRD_OBJS_DBG)
	$(AR) rv $(ODIR)/libggrd.dbg.a $(GGRD_OBJS_DBG)
	ranlib $(ODIR)/libggrd.dbg.a 

#
# object rules
#
$(ODIR)/hc_init.o: hc_init.c  $(INCS) $(PREM_INC)
	$(CC) $(CFLAGS) $(INC_FLAGS) $(DEFINES) $(PREM_DEFINES) -c $(SDIR)/hc_init.c -o $(ODIR)/hc_init.o

$(ODIR)/hc_init.dbg.o: hc_init.c  $(INCS) $(PREM_INC)
	$(CC) $(CFLAGS_DEBUG) $(INC_FLAGS) \
	$(DEFINES) $(PREM_DEFINES) -c $(SDIR)/hc_init.c -o $(ODIR)/hc_init.dbg.o

#
# ggrd/GMT stuff
#
$(ODIR)/ggrd_velinterpol.o: ggrd_velinterpol.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES) \
	-c $(SDIR)/ggrd/ggrd_velinterpol.c -o $(ODIR)/ggrd_velinterpol.o
$(ODIR)/ggrd_readgrds.o: ggrd_readgrds.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES) \
	-c $(SDIR)/ggrd/ggrd_readgrds.c -o $(ODIR)/ggrd_readgrds.o
$(ODIR)/ggrd_grdtrack_util.o: ggrd_grdtrack_util.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES) \
	-c $(SDIR)/ggrd/ggrd_grdtrack_util.c -o $(ODIR)/ggrd_grdtrack_util.o
$(ODIR)/sh_exp_ggrd.o: sh_exp_ggrd.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES) \
	-c $(SDIR)/ggrd/sh_exp_ggrd.c -o $(ODIR)/sh_exp_ggrd.o
$(ODIR)/sh_ana.o: sh_ana.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES) \
	-c $(SDIR)/sh/sh_ana.c -o $(ODIR)/sh_ana.o
$(ODIR)/sh_syn.o: sh_syn.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES)  \
	-c $(SDIR)/sh/sh_syn.c -o $(ODIR)/sh_syn.o
# debug version
$(ODIR)/ggrd_velinterpol.dbg.o: ggrd_velinterpol.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS_DEBUG) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES) \
	-c $(SDIR)/ggrd/ggrd_velinterpol.c -o $(ODIR)/ggrd_velinterpol.dbg.o
$(ODIR)/ggrd_readgrds.dbg.o: ggrd_readgrds.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS_DEBUG) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES) \
	-c $(SDIR)/ggrd/ggrd_readgrds.c -o $(ODIR)/ggrd_readgrds.dbg.o
$(ODIR)/ggrd_grdtrack_util.dbg.o: ggrd_grdtrack_util.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS_DEBUG) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES) \
	-c $(SDIR)/ggrd/ggrd_grdtrack_util.c -o $(ODIR)/ggrd_grdtrack_util.dbg.o
$(ODIR)/sh_exp_ggrd.dbg.o: sh_exp_ggrd.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS_DEBUG) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES) \
	-c $(SDIR)/ggrd/sh_exp_ggrd.c -o $(ODIR)/sh_exp_ggrd.dbg.o
$(ODIR)/sh_ana.dbg.o: sh_ana.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS_DEBUG) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES) \
	-c $(SDIR)/sh/sh_ana.c -o $(ODIR)/sh_ana.dbg.o
$(ODIR)/sh_syn.dbg.o: sh_syn.c  $(INCS) $(GGRD_INCS)
	$(CC) $(CFLAGS_DEBUG) $(INC_FLAGS) $(DEFINES) $(GGRD_DEFINES)  \
	-c $(SDIR)/sh/sh_syn.c -o $(ODIR)/sh_syn.dbg.o

#
# general rules
#
# debugging objects
$(ODIR)/%.dbg.o: %.c  $(INCS)
	$(CC) $(CFLAGS_DEBUG) -DHC_DEBUG $(INC_FLAGS) $(DEFINES) -c $< -o $(ODIR)/$*.dbg.o

$(ODIR)/%.dbg.o: %.f90 $(INCS)
	$(F90) $(F90FLAGS_DEBUG) -DHC_DEBUG $(DEFINES) -c $< -o $(ODIR)/$*.dbg.o


$(ODIR)/%.o: %.c  $(INCS)
	$(CC) $(CFLAGS) $(INC_FLAGS) $(DEFINES) -c $< -o $(ODIR)/$*.o

$(ODIR)/%.o: %.f90 $(INCS)
	$(F90) $(F90FLAGS) $(DEFINES) -c $< -o $(ODIR)/$*.o

