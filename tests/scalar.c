#include "../scalar.h"
#include "../decimal.h"
#include "../ziran_math.h"
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static uint64_t state = 81923;

static unsigned next(void) {
  state = state * UINT64_C(6364136223846793005) + 1;
  return (unsigned)(state >> 32);
}

static void check(const char *digits, size_t n, int exponent) {
  char text[1500];
  snprintf(text, sizeof text, "%.*se%d", (int)n, digits, exponent);
  double expected = strtod(text, NULL), actual = ziran_decimal(digits, n, exponent);
  if (memcmp(&expected, &actual, sizeof actual)) {
    fprintf(stderr, "decimal mismatch %s: %a != %a\n", text, actual, expected);
    exit(1);
  }
}

static void decimal_test(void) {
  const char *edges[] = {"0",
                         "1",
                         "5",
                         "25",
                         "123456789012345678901234567890",
                         "9007199254740993",
                         "17976931348623157",
                         "22250738585072014",
                         "49406564584124654"};
  for (size_t i = 0; i < sizeof edges / sizeof *edges; i++) {
    for (int e = -1425; e < 325; e++) {
      check(edges[i], strlen(edges[i]), e);
    }
  }
  char digits[1301];
  for (int trial = 0; trial < 10000; trial++) {
    size_t n = 1 + next() % 1300;
    for (size_t j = 0; j < n; j++) {
      digits[j] = (char)('0' + next() % 10);
    }
    digits[n] = 0;
    check(digits, n, (int)(next() % 680) - 350 - (int)n);
  }
  /* Exact midpoint at 1, then a nonzero digit beyond the retained prefix. */
  const char *mid = "100000000000000011102230246251565404236316680908203125";
  memset(digits, '0', 1200);
  memcpy(digits, mid, strlen(mid));
  digits[1199] = '1';
  check(digits, 1200, -1199);
  digits[1199] = '0';
  check(digits, 1200, -1199);
  puts("PASS exact decimal conversion: 25752 strtod differential vectors incl "
       "long-prefix midpoint/sticky rounding");
}

static void radix_test(void) {
  static const char alphabet[] = "0123456789abcdefghijklmnopqrstuv";
  const uint64_t edges[] = {0,
                            1,
                            3,
                            31,
                            UINT64_C(9007199254740991),
                            UINT64_C(9007199254740993),
                            UINT64_C(9007199254740995),
                            UINT64_MAX};
  for (unsigned i = 0; i < 508; i++) {
    uint64_t value = i < 8 ? edges[i] : ((uint64_t)next() << 32) | next();
    for (unsigned width = 1; width <= 5; width++) {
      char text[65];
      size_t count = 0;
      uint64_t remaining = value;
      do {
        text[count++] = alphabet[remaining & ((1u << width) - 1)];
        remaining >>= width;
      } while (remaining);
      for (size_t j = 0; j < count / 2; j++) {
        char swap = text[j];
        text[j] = text[count - j - 1];
        text[count - j - 1] = swap;
      }
      assert(ziran_radix_integer(text, count, width) == (double)value);
    }
  }
  assert(ziran_radix_integer("UV", 2, 5) == 991);
  assert(isnan(ziran_radix_integer("w", 1, 5)));
  assert(isnan(ziran_radix_integer("4", 1, 2)));
  assert(isnan(ziran_radix_integer("0", 1, 0)));
  assert(isnan(ziran_radix_integer("0", 1, 6)));
  for (unsigned width = 1; width <= 5; width++) {
    char long_input[1100];
    memset(long_input, '1', sizeof long_input);
    assert(isinf(ziran_radix_integer(long_input, sizeof long_input, width)));
    long_input[sizeof long_input - 1] = '!';
    assert(isnan(ziran_radix_integer(long_input, sizeof long_input, width)));
  }
  puts("PASS exact radix conversion: 2540 integer differential vectors, bases "
       "2/4/8/16/32 and overflow validation");
}

int main(void) {
  decimal_test();
  double short_value;
  for (int e = -22; e <= 22; e++) {
    for (unsigned i = 0; i < 100; i++) {
      char digits[24];
      int n = snprintf(digits, sizeof digits, "%u%05u", next(), next() % 100000);
      assert(ziran_decimal_short(digits, n, e, &short_value));
      assert(short_value == ziran_decimal(digits, n, e));
    }
  }
  assert(ziran_decimal_short("9007199254740992", 16, -1, &short_value));
  assert(!ziran_decimal_short("9007199254740993", 16, -1, &short_value));
  assert(!ziran_decimal_short("1", 1, -23, &short_value));
  assert(!ziran_decimal_short("1", 1, 23, &short_value));
  for (unsigned operation = ZIRAN_ABS; operation <= ZIRAN_HYPOT; operation++) {
    assert(ziran_scalar_arity(operation) == (operation < ZIRAN_ATAN2 ? 1u : 2u));
  }
  assert(ziran_scalar_arity(ZIRAN_HYPOT + 1) == 0);
  assert(isnan(zx_math_pow(2, INFINITY)));
  assert(isnan(zx_math_pow(2, 0.5)));
  assert(zx_math_pow(2, -1) == 0);
  assert(zx_math_pow(2, 10) == 1024);
  assert(isnan(zx_math_gcd(INFINITY, 2)));
  assert(isnan(zx_math_gcd(2, NAN)));
  assert(isnan(zx_math_lcm(INFINITY, 0)));
  assert(zx_math_gcd(54, 24) == 6);
  assert(isnan(zx_math_isqrt(INFINITY)));
  assert(isnan(zx_math_isqrt(NAN)));
  assert(zx_math_isqrt(9007199254740991.0) == 94906265);
  assert(zx_math_isqrt(4294967296.0) == 65536);
  assert(zx_math_isqrt(0x1.fffffffffffffp105) == 9007199254740991.0);
  assert(zx_math_isqrt(15) == 3);
  assert(zx_math_isqrt(-1) == 0);
  assert(ziran_round_half_up(0.5) == 1);
  assert(signbit(ziran_round_half_up(-0.5)));
  assert(ziran_round_half_up(4503599627370495.5) == 4503599627370496.0);
  assert(signbit(ziran_sign(-0.0)));
  assert(isnan(ziran_sign(NAN)));
  assert(ziran_modulo_u32(INFINITY) == 0);
  assert(ziran_modulo_u32(NAN) == 0);
  assert(ziran_modulo_u32(-1) == UINT32_MAX);
  assert(ziran_clz32(0) == 32 && ziran_clz32(1) == 31);
  assert(ziran_signed32(UINT32_MAX) == -1);

  assert(ziran_scalar(ZIRAN_CBRT, 27, 0) == ziran_cbrt(27));
  assert(ziran_scalar(ZIRAN_POW, 1, INFINITY) == 1);
  assert(signbit(ziran_scalar(ZIRAN_MINIMUM, 0, -0.0)));
  assert(!signbit(ziran_scalar(ZIRAN_MAXIMUM, -0.0, 0)));
  assert(isnan(ziran_scalar(ZIRAN_MINIMUM, NAN, 1)));
  assert(ziran_scalar(ZIRAN_HYPOT, NAN, INFINITY) == INFINITY);
  assert(ziran_scalar(ZIRAN_FROUND, 16777217, 0) == 16777216);
  assert(ziran_scalar(ZIRAN_F16ROUND, 2049, 0) == 2048);
  assert(ziran_radix_integer("20000000000001", 14, 4) == 9007199254740992.0);
  assert(ziran_radix_integer("20000000000003", 14, 4) == 9007199254740996.0);
  assert(ziran_radix_integer("0", 1, 2) == 0);
  assert(isnan(ziran_radix_integer("2", 1, 1)));
  assert(isnan(ziran_radix_integer("", 0, 4)));
  assert(isinf(ziran_decimal("1", 1, INT64_MAX)));
  assert(ziran_decimal("1", 1, INT64_MIN) == 0);
  radix_test();
  puts("PASS standalone scalar core, numeric input guards and radix rounding");
  return 0;
}
