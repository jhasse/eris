/*
** Mathematical functions that give the same results on every platform
** See Copyright Notice in lua.h
*/

#ifndef lportmath_h
#define lportmath_h

#include "lua.h"


/*
** The C library's 'sin', 'pow' and so on may round the last bit
** differently from one platform to the next, e.g. glibc's and macOS', so
** that a script that's run on several of them comes to different results.
** 'l_portop(op)' is like 'l_mathop(op)', but the same everywhere, as long
** as lua_Number is a double.
*/
#if LUA_FLOAT_TYPE == LUA_FLOAT_DOUBLE

#define l_portop(op)		l_port_##op

LUAI_FUNC double l_port_sin (double x);
LUAI_FUNC double l_port_cos (double x);
LUAI_FUNC double l_port_tan (double x);
LUAI_FUNC double l_port_asin (double x);
LUAI_FUNC double l_port_acos (double x);
LUAI_FUNC double l_port_atan2 (double y, double x);
LUAI_FUNC double l_port_exp (double x);
LUAI_FUNC double l_port_log (double x);
LUAI_FUNC double l_port_log2 (double x);
LUAI_FUNC double l_port_log10 (double x);
LUAI_FUNC double l_port_pow (double x, double y);

#else

#define l_portop(op)		l_mathop(op)

#endif

#endif
