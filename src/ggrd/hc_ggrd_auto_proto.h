/*

  prototypes of the ggrd routines, for the precision selected with
  HC_PRECISION (see hc.h): hc_ggrd_auto_proto_double.h and
  hc_ggrd_auto_proto_float.h are generated with cproto (make
  ggrd_proto, after removing them, needs GMT)

*/
#if HC_PRECISION == 8
#include "hc_ggrd_auto_proto_float.h"
#else
#include "hc_ggrd_auto_proto_double.h"
#endif
