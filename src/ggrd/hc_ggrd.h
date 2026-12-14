#include "hc.h"

#ifndef NO_GMT

#ifndef USE_GMT6
/* GMT 4 headers; for GMT 6, the GMT headers are only included in
   ggrd_grdtrack_util.c and ggrd_readgrds.c */
#ifndef __GMT_INCLUDED__
#define _GMT_MATH_H		/* gmt_math.h led to clashes with some other codes */
#include "gmt.h"
#include "gmt_bcr.h"
#include "gmt_math.h"
#define __GMT_INCLUDED__
#endif
#endif
#ifndef irint
#define irint(x) ((int)rint(x))
#endif

/*
  dealing with velocity grids

*/
#include "ggrd_grdtrack_util.h"
#include "hc_ggrd_auto_proto.h"
#endif
