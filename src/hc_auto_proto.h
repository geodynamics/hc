/*

  prototypes of the hc routines, for the precision selected with
  HC_PRECISION (see hc.h): hc_auto_proto_double.h and
  hc_auto_proto_float.h are generated with cproto (make proto, after
  removing them)

*/
#if HC_PRECISION == 8
#include "hc_auto_proto_float.h"
#else
#include "hc_auto_proto_double.h"
#endif
