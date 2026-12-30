/*
** Checks that what scripts work out with 'math.sin', '^' and so on is, bit
** for bit, what it is on every other platform, see src/lportmath.h, and
** close to what the C library says
*/

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "lua.h"
#include "lualib.h"
#include "lauxlib.h"

/* FNV-1a over the bits of all the results, the same on every platform */
#define EXPECTED UINT64_C(0x4b9376f724e574f3)

#define COUNT 200000

/* xorshift64*, for the same numbers to try everywhere */
static uint64_t state = 1;

static double between(double min, double max)
{
	state ^= state >> 12;
	state ^= state << 25;
	state ^= state >> 27;
	return min + (max - min) * ((double)((state * UINT64_C(2685821657736338717)) >> 11) /
	                            9007199254740992.0);
}

static int64_t bits(double value)
{
	int64_t result;
	memcpy(&result, &value, sizeof(result));
	return result;
}

static uint64_t hash = UINT64_C(14695981039346656037);
static int failed = 0;

/* Calls 'name', a function of the script's that takes x and y */
static double call(lua_State *L, const char *name, double x, double y)
{
	double result;
	int i;
	lua_getglobal(L, name);
	lua_pushnumber(L, x);
	lua_pushnumber(L, y);
	if (lua_pcall(L, 2, 1, 0) != LUA_OK) {
		fprintf(stderr, "%s: %s\n", name, lua_tostring(L, -1));
		failed = 1;
	}
	result = (double)lua_tonumber(L, -1);
	lua_pop(L, 1);
	for (i = 0; i < 64; i += 8) {
		hash = (hash ^ ((uint64_t)bits(result) >> i & 0xff)) * UINT64_C(1099511628211);
	}
	return result;
}

static void check(lua_State *L, const char *name, double x, double y, double expected)
{
	const double result = call(L, name, x, y);
	/* They're all off by less than 2 units in the last place, and so should the C library be */
	const int64_t off = bits(fabs(result)) - bits(fabs(expected));
	if (off > 3 || off < -3 || signbit(result) != signbit(expected)) {
		fprintf(stderr, "%s(%.17g, %.17g) is %.17g rather than %.17g\n", name, x, y, result,
		        expected);
		failed = 1;
	}
}

static const char script[] =
	"function sin(x) return math.sin(x) end\n"
	"function cos(x) return math.cos(x) end\n"
	"function tan(x) return math.tan(x) end\n"
	"function asin(x) return math.asin(x) end\n"
	"function acos(x) return math.acos(x) end\n"
	"function atan(y, x) return math.atan(y, x) end\n"
	"function exp(x) return math.exp(x) end\n"
	"function log(x) return math.log(x) end\n"
	"function log2(x) return math.log(x, 2) end\n"
	"function log10(x) return math.log(x, 10) end\n"
	"function pow(x, y) return x ^ y end\n"
	/* What's exact has to be */
	"assert(math.sin(0) == 0 and math.cos(0) == 1 and math.tan(0) == 0)\n"
	"assert(math.atan(0, 1) == 0 and math.atan(0, -1) == math.pi)\n"
	"assert(math.atan(1, 0) == math.pi / 2 and math.atan(-1, 0) == -math.pi / 2)\n"
	"assert(math.atan(math.huge) == math.pi / 2)\n"
	"assert(math.acos(1) == 0 and math.acos(-1) == math.pi and math.asin(1) == math.pi / 2)\n"
	"assert(math.exp(0) == 1 and math.exp(-math.huge) == 0 and math.exp(1000) == math.huge)\n"
	"assert(math.log(1) == 0 and math.log(0) == -math.huge and math.log(8, 2) == 3)\n"
	"assert(math.log(1000, 10) == 3 and 4 ^ 0.5 == 2)\n"
	"assert(2 ^ 100 == 2.0 ^ 50 * 2.0 ^ 50 and 0 ^ 0.5 == 0 and math.huge ^ -0.5 == 0)\n"
	"for _, nan in ipairs{ math.sin(math.huge), math.asin(2), math.acos(-2), math.log(-1),\n"
	"                      (-8) ^ 0.5, math.exp(0 / 0), math.atan(0 / 0) } do\n"
	"	assert(nan ~= nan)\n"
	"end\n";

int main(void)
{
	int i;
	lua_State *L = luaL_newstate();
	luaL_openlibs(L);
	if (luaL_dostring(L, script)) {
		fprintf(stderr, "%s\n", lua_tostring(L, -1));
		return 1;
	}
	for (i = 0; i < COUNT && !failed; i++) {
		/* Mostly angles, but some that are far too big for one as well */
		const double angle = i % 4 ? between(-10, 10) : between(-1e15, 1e15);
		const double x = between(-1000, 1000);
		const double y = between(-1000, 1000);
		const double one = between(-1, 1);
		const double power = between(-700, 700);
		const double positive = i % 2 ? between(0, 2) : between(0, 1e6);
		const double exponent = between(-50, 50);
		check(L, "sin", angle, 0, sin(angle));
		check(L, "cos", angle, 0, cos(angle));
		check(L, "tan", angle, 0, tan(angle));
		check(L, "asin", one, 0, asin(one));
		check(L, "acos", one, 0, acos(one));
		check(L, "atan", y, x, atan2(y, x));
		check(L, "exp", power, 0, exp(power));
		check(L, "log", positive, 0, log(positive));
		check(L, "log2", positive, 0, log2(positive));
		check(L, "log10", positive, 0, log10(positive));
		check(L, "pow", positive, exponent, pow(positive, exponent));
	}
	lua_close(L);
	if (!failed && hash != EXPECTED) {
		fprintf(stderr, "The results' hash is 0x%016llx rather than 0x%016llx\n",
		        (unsigned long long)hash, (unsigned long long)EXPECTED);
		failed = 1;
	}
	return failed;
}
