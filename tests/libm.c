/* Portable libm: exact bits on every host. Build with a host C compiler or
 * the Ziran C frontend; both must print the same line. */
#include "../libm.h"
#include "../scalar.h"
#include <inttypes.h>
#include <stdio.h>
#include <string.h>

static int failures;

static uint64_t bits(double value) {
  uint64_t result;
  memcpy(&result, &value, sizeof result);
  return result;
}

static double from_bits(uint64_t value) {
  double result;
  memcpy(&result, &value, sizeof result);
  return result;
}

static void expect(const char *name, double actual, uint64_t expected) {
  if (bits(actual) != expected) {
    printf("FAIL %s: %016" PRIx64 " != %016" PRIx64 "\n", name, bits(actual), expected);
    failures++;
  }
}

/* Special values, then pseudo-random bit patterns and uniform inputs in
 * [-scale * 2^52, scale * 2^52). Inputs use exact integer operations only, so
 * a compiler that fuses multiply-adds in this file cannot change them. The
 * digests pin every result bit. */
static uint64_t state;

static uint64_t next(void) {
  state ^= state << 13;
  state ^= state >> 7;
  state ^= state << 17;
  return state;
}

static double input(size_t i, double scale) {
  return i & 1 ? from_bits(next())
               : (double)((int64_t)(next() >> 11) - INT64_C(0x10000000000000)) * scale;
}

static const uint64_t specials[] = {
    0x0000000000000000u, 0x8000000000000000u, 0x0000000000000001u, 0x8000000000000001u,
    0x0010000000000000u, 0x3fe0000000000000u, 0xbfe0000000000000u, 0x3ff0000000000000u,
    0xbff0000000000000u, 0x3fefffffffffffffu, 0x4000000000000000u, 0xc000000000000000u,
    0x3ff921fb54442d18u, 0x400921fb54442d18u, 0x3fe921fb54442d18u, 0x40862e42fefa39efu,
    0xc0874910d52d3051u, 0x7fefffffffffffffu, 0xffefffffffffffffu, 0x7ff0000000000000u,
    0xfff0000000000000u, 0x7ff8000000000000u, 0xfff8000000000001u, 0x3fb999999999999au,
    0x4415af1d78b58c40u, 0x7e37e43c8800759cu, 0x4340000000000000u};
#define SPECIALS (sizeof specials / sizeof *specials)
#define COUNT 4096

static uint64_t digest(double (*f)(double), double (*g)(double, double), double scale) {
  size_t fixed = g ? SPECIALS * SPECIALS : SPECIALS;
  uint64_t hash = UINT64_C(0xcbf29ce484222325);
  state = UINT64_C(0x9e3779b97f4a7c15);
  for (size_t i = 0; i < fixed + COUNT; i++) {
    double x, y = 0;
    if (i < fixed) {
      x = from_bits(specials[g ? i / SPECIALS : i]);
      y = from_bits(specials[g ? i % SPECIALS : 0]);
    } else {
      x = input(i, scale);
      y = i % 3 ? input(i + 1, 0x1p-46) : (double)((int64_t)(next() >> 58) - 32);
    }
    uint64_t result = bits(g ? g(x, y) : f(x));
    for (int b = 0; b < 64; b += 8) {
      hash = (hash ^ ((result >> b) & 0xff)) * UINT64_C(0x100000001b3);
    }
  }
  return hash;
}

int main(void) {
  /* Correctly rounded reference values (MPFR) for ordinary inputs. */
  expect("sin(1)", ziran_sin(1), 0x3feaed548f090ceeu);
  expect("cos(1)", ziran_cos(1), 0x3fe14a280fb5068cu);
  expect("tan(1)", ziran_tan(1), 0x3ff8eb245cbee3a6u);
  expect("exp(1)", ziran_exp(1), 0x4005bf0a8b145769u);
  expect("log(10)", ziran_log(10), 0x40026bb1bbb55516u);
  expect("log2(10)", ziran_log2(10), 0x400a934f0979a371u);
  expect("log10(2)", ziran_log10(2), 0x3fd34413509f79ffu);
  expect("pow(2, 0.5)", ziran_pow(2, 0.5), 0x3ff6a09e667f3bcdu);
  expect("atan2(1, 1)", ziran_atan2(1, 1), 0x3fe921fb54442d18u);
  expect("hypot(3, 4)", ziran_hypot(3, 4), 0x4014000000000000u);
  expect("cbrt(27)", ziran_cbrt(27), 0x4008000000000000u);
  /* Large argument reduction and the special cases callers rely on. */
  expect("sin(0x1p1000)", ziran_sin(0x1p1000), 0xbfc460b8ae1c886eu);
  expect("sin(-0)", ziran_sin(-0.0), 0x8000000000000000u);
  expect("atan2(-0, -1)", ziran_atan2(-0.0, -1), 0xc00921fb54442d18u);
  expect("pow(-0, -1)", ziran_pow(-0.0, -1), 0xfff0000000000000u);
  expect("pow(-1, inf)", ziran_pow(-1, INFINITY), 0x3ff0000000000000u);
  expect("exp(-inf)", ziran_exp(-INFINITY), 0x0000000000000000u);
  expect("exp(710)", ziran_exp(710), 0x7ff0000000000000u);
  expect("log(0)", ziran_log(0), 0xfff0000000000000u);
  /* One quiet NaN, whatever the host's default NaN or the input payload. */
  expect("acos(2)", ziran_acos(2), 0x7ff8000000000000u);
  expect("sin(-inf)", ziran_sin(-INFINITY), 0x7ff8000000000000u);
  expect("log(-1)", ziran_log(-1), 0x7ff8000000000000u);
  expect("sqrt(-1)", ziran_scalar(ZIRAN_SQRT, -1, 0), 0x7ff8000000000000u);
  expect("exp(-nan)", ziran_exp(from_bits(0xfff8000000000123u)), 0x7ff8000000000000u);
  /* musl 1.2.6 returns finite values for -0x1p26 < x <= -2. */
  expect("acosh(-4)", ziran_acosh(-4), 0x7ff8000000000000u);
  expect("acosh(-0x1.b2fe3cdb959dap+19)", ziran_acosh(-0x1.b2fe3cdb959dap+19),
         0x7ff8000000000000u);

  static const struct {
    const char *name;
    double (*f)(double);
    double (*g)(double, double);
    double scale;
    uint64_t digest;
  } cases[] = {
      {"acos", ziran_acos, 0, 0x1p-52, 0xca647f93596672c5u},
      {"acosh", ziran_acosh, 0, 0x1p-39, 0x9e2b2edee1de55d3u},
      {"asin", ziran_asin, 0, 0x1p-52, 0x04a24064a818f81bu},
      {"asinh", ziran_asinh, 0, 0x1p-39, 0xcf91fc90f2b56efeu},
      {"atan", ziran_atan, 0, 0x1p-46, 0x4021de3b71f4cf42u},
      {"atanh", ziran_atanh, 0, 0x1p-52, 0x4e36c4e7caa00245u},
      {"cbrt", ziran_cbrt, 0, 0x1p-32, 0x1ac2306f0fff2c7du},
      {"cos", ziran_cos, 0, 0x1p-45, 0xe7fd6ed556e1b32cu},
      {"cosh", ziran_cosh, 0, 0x1p-42, 0x03fb0e2a517e5c33u},
      {"exp", ziran_exp, 0, 0x1p-42, 0xce7e96804c85f742u},
      {"expm1", ziran_expm1, 0, 0x1p-42, 0x02b38a092f04e4efu},
      {"log", ziran_log, 0, 0x1p-32, 0x097bab5bf75aa013u},
      {"log10", ziran_log10, 0, 0x1p-32, 0xa72833c2cf865868u},
      {"log1p", ziran_log1p, 0, 0x1p-45, 0x0ca368dc67161516u},
      {"log2", ziran_log2, 0, 0x1p-32, 0x99d41a1d7bf578f2u},
      {"sin", ziran_sin, 0, 0x1p-45, 0xa30c27038059cd0bu},
      {"sinh", ziran_sinh, 0, 0x1p-42, 0x8d2b959a0a7b59c3u},
      {"tan", ziran_tan, 0, 0x1p-45, 0x662c76f7ef902d74u},
      {"tanh", ziran_tanh, 0, 0x1p-47, 0x201ec5c1fe3fa41eu},
      {"atan2", 0, ziran_atan2, 0x1p-45, 0x8d7065c0a63242b4u},
      {"hypot", 0, ziran_hypot, 0x1p-42, 0x4b3d4727f87ea670u},
      {"pow", 0, ziran_pow, 0x1p-47, 0xd91eed0bf47fdf6cu},
  };

  for (size_t i = 0; i < sizeof cases / sizeof *cases; i++) {
    uint64_t actual = digest(cases[i].f, cases[i].g, cases[i].scale);
    if (actual != cases[i].digest) {
      printf("FAIL %s digest: %016" PRIx64 " != %016" PRIx64 "\n", cases[i].name,
             actual, cases[i].digest);
      failures++;
    }
  }
  if (failures) {
    return 1;
  }
  puts("PASS portable libm: 22 functions, exact bits");
  return 0;
}
