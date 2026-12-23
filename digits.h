#ifndef ZIRAN_DIGITS_H
#define ZIRAN_DIGITS_H

#include "bigint.h"

/* Shortest decimal digits of a binary64 value: the fewest significant digits
 * that read back as exactly the same double under round-to-nearest-even.
 * When several digit strings of that length qualify, the closest to the exact
 * value wins and an exact tie takes the even last digit, which is what
 * ECMAScript Number::toString and Python repr require. The free-format
 * algorithm of Steele & White and Burger & Dybvig runs on exact integers, so
 * it needs neither the host's printf nor its locale. Language rules for signs,
 * exponent notation and special values belong to each adapter. */

/* Enough limbs for every intermediate of a finite binary64 input. */
#define ZIRAN_DIGITS_LIMBS 40

typedef union {
  ZiranBigInt value;
  unsigned char storage[sizeof(ZiranBigInt) + ZIRAN_DIGITS_LIMBS * sizeof(uint32_t)];
} ZiranDigitsInteger;

static inline ZiranBigInt *ziran_digits_integer(ZiranDigitsInteger *v, uint64_t x) {
  memset(v, 0, sizeof *v);
  return ziran_bigint_set_u64(&v->value, x, 0);
}

static inline void ziran_digits_shift(ZiranBigInt *v, unsigned bits) {
  size_t whole = bits / 32, part = bits % 32;
  if (!v->n) {
    return;
  }
  for (size_t i = v->n + whole + 1; i-- > 0;) {
    uint32_t high = i >= whole && i - whole < v->n ? v->words[i - whole] : 0;
    uint32_t low = i >= whole + 1 && i - whole - 1 < v->n ? v->words[i - whole - 1] : 0;
    v->words[i] = part ? high << part | low >> (32 - part) : high;
  }
  v->n += whole + 1;
  ziran_bigint_trim(v);
}

static inline void ziran_digits_power10(ZiranBigInt *v, unsigned exponent) {
  for (; exponent >= 9; exponent -= 9) {
    ziran_bigint_scale(v, 1000000000u, 0);
  }
  static const uint32_t small[9] = {1,      10,      100,      1000,     10000,
                                    100000, 1000000, 10000000, 100000000};
  ziran_bigint_scale(v, small[exponent], 0);
}

/* Compares a + b with c. */
static inline int ziran_digits_sum_compare(const ZiranBigInt *a, const ZiranBigInt *b,
                                           const ZiranBigInt *c) {
  ZiranDigitsInteger sum;
  memset(&sum, 0, sizeof sum);
  ziran_bigint_sum(&sum.value, a, b, 0);
  return ziran_bigint_magnitude(&sum.value, c);
}

/* The digits of a value below 10^15 with at most seven decimals, as
 * ziran_shortest_digits gives them, or 0 for any other value. The first number of
 * decimals that divides back to the value has the fewest digits: whole numbers of
 * this size lie much further apart than the values that round to one number. */
static inline int ziran_short_digits(double value, char digits[18], int *exponent) {
  double power = 1;
  for (int decimals = 0; decimals <= 7; decimals++, power *= 10) {
    double scaled = value * power;
    if (!(scaled < 1e15)) {
      break;
    }
    double whole = floor(scaled + 0.5), gap = fabs(scaled - whole);
    if (whole < 1 || gap > whole * 1e-15 || whole / power != value) {
      continue;
    }
    char reversed[16] = {0};
    int count = 0, zeros = 0;
    for (uint64_t rest = (uint64_t)whole; rest; rest /= 10) {
      reversed[count++] = (char)('0' + (int)(rest % 10));
    }
    while (zeros < count && reversed[zeros] == '0') {
      zeros++;
    }
    *exponent = count - decimals;
    for (int i = count; i > zeros; i--) {
      digits[count - i] = reversed[i - 1];
    }
    return count - zeros;
  }
  return 0;
}

/* Writes the shortest digits of a positive finite value as ASCII without a
 * terminator and returns their count (at most 17). The value equals
 * 0.d1d2...dn * 10^*exponent. */
static inline int ziran_shortest_digits(double value, char digits[18], int *exponent) {
  int few = ziran_short_digits(value, digits, exponent);
  if (few) {
    return few;
  }
  int binary;
  double fraction = frexp(value, &binary);
  uint64_t significand;
  int shift;
  if (binary - 53 < -1074) {
    significand = (uint64_t)ldexp(value, 1074);
    shift = -1074;
  } else {
    significand = (uint64_t)ldexp(fraction, 53);
    shift = binary - 53;
  }
  int inclusive = !(significand & 1);
  int uneven = significand == UINT64_C(1) << 52 && shift > -1074;
  ZiranDigitsInteger r, s, plus, minus;
  ZiranBigInt *rv = ziran_digits_integer(&r, significand);
  ZiranBigInt *sv = ziran_digits_integer(&s, 1);
  ZiranBigInt *pv = ziran_digits_integer(&plus, 1);
  ZiranBigInt *mv = ziran_digits_integer(&minus, 1);
  /* value = r / s; the rounding interval reaches (r - minus) / s and
     (r + plus) / s, halfway to each neighbour. */
  if (shift >= 0) {
    ziran_digits_shift(rv, (unsigned)shift + 1 + uneven);
    ziran_digits_shift(sv, 1 + uneven);
    ziran_digits_shift(pv, (unsigned)shift + uneven);
    ziran_digits_shift(mv, (unsigned)shift);
  } else {
    ziran_digits_shift(rv, 1 + uneven);
    ziran_digits_shift(sv, (unsigned)(1 - shift) + uneven);
    ziran_digits_shift(pv, uneven);
  }
  int k = (int)ceil(log10(value) - 1e-10);
  if (k >= 0) {
    ziran_digits_power10(sv, (unsigned)k);
  } else {
    ziran_digits_power10(rv, (unsigned)-k);
    ziran_digits_power10(pv, (unsigned)-k);
    ziran_digits_power10(mv, (unsigned)-k);
  }
  /* Make k the least exponent whose power of ten lies above the rounding
     interval. The final scaling by ten also prepares the first digit. */
  for (;;) {
    int high = ziran_digits_sum_compare(rv, pv, sv);
    if (inclusive ? high < 0 : high <= 0) {
      break;
    }
    ziran_bigint_scale(sv, 10, 0);
    k++;
  }
  for (;;) {
    ziran_bigint_scale(rv, 10, 0);
    ziran_bigint_scale(pv, 10, 0);
    ziran_bigint_scale(mv, 10, 0);
    int high = ziran_digits_sum_compare(rv, pv, sv);
    if (inclusive ? high >= 0 : high > 0) {
      break;
    }
    k--;
  }
  int count = 0;
  for (;;) {
    int digit = 0;
    while (ziran_bigint_magnitude(rv, sv) >= 0) {
      ziran_bigint_subtract_magnitude(rv, sv);
      digit++;
    }
    int low = ziran_bigint_magnitude(rv, mv);
    int high = ziran_digits_sum_compare(rv, pv, sv);
    int stop_low = inclusive ? low <= 0 : low < 0;
    int stop_high = inclusive ? high >= 0 : high > 0;
    if (stop_low || stop_high) {
      if (stop_high && (!stop_low || ziran_digits_sum_compare(rv, rv, sv) > 0 ||
                        (ziran_digits_sum_compare(rv, rv, sv) == 0 && (digit & 1)))) {
        digit++;
      }
      digits[count++] = (char)('0' + digit);
      break;
    }
    digits[count++] = (char)('0' + digit);
    ziran_bigint_scale(rv, 10, 0);
    ziran_bigint_scale(pv, 10, 0);
    ziran_bigint_scale(mv, 10, 0);
  }
  for (int i = count; i-- > 0;) {
    if (digits[i] <= '9') {
      break;
    }
    digits[i] = '0';
    if (i) {
      digits[i - 1]++;
    } else {
      memmove(digits + 1, digits, (size_t)count);
      digits[0] = '1';
      count++;
      k++;
    }
  }
  while (count > 1 && digits[count - 1] == '0') {
    count--;
  }
  *exponent = k;
  return count;
}

/* Room for every digit of a binary64 value, which needs at most 767. */
#define ZIRAN_EXACT_DIGITS 820

/* Writes every decimal digit of a positive finite value as ASCII without a
 * terminator and returns their count. A binary64 value is m * 2^e exactly,
 * so its expansion ends: at most 767 significant digits, none of them
 * leading or trailing zeros. The value equals 0.d1d2...dn * 10^*exponent.
 * Fixed-precision formats round these digits with ziran_round_digits. */
static inline int ziran_exact_digits(double value, char digits[ZIRAN_EXACT_DIGITS],
                                     int *exponent) {
  /* value = mantissa * 2^binary with 2^52 <= mantissa < 2^53; doubling and
     halving are exact. */
  double scaled = value;
  int binary = 0;
  while (scaled >= 9007199254740992.0) {
    scaled *= 0.5;
    binary++;
  }
  while (scaled < 4503599627370496.0) {
    scaled += scaled;
    binary--;
  }
  uint64_t mantissa = (uint64_t)scaled;
  /* Decimal limbs of nine digits, least significant first: the integer
     mantissa * 2^binary, or mantissa * 5^-binary scaled by 10^binary. */
  uint32_t limbs[100];
  int count = 0;
  while (mantissa) {
    limbs[count++] = (uint32_t)(mantissa % 1000000000u);
    mantissa /= 1000000000u;
  }
  unsigned factor = binary >= 0 ? 2u : 5u;
  for (int step = binary >= 0 ? binary : -binary; step > 0; step--) {
    uint32_t carry = 0;
    for (int j = 0; j < count; j++) {
      uint64_t product = (uint64_t)limbs[j] * factor + carry;
      limbs[j] = (uint32_t)(product % 1000000000u);
      carry = (uint32_t)(product / 1000000000u);
    }
    if (carry) {
      limbs[count++] = carry;
    }
  }
  int total = 0;
  char top[10];
  int width = 0;
  for (uint32_t limb = limbs[count - 1]; limb; limb /= 10u) {
    top[width++] = (char)('0' + limb % 10u);
  }
  while (width) {
    digits[total++] = top[--width];
  }
  for (int j = count - 1; j-- > 0;) {
    uint32_t limb = limbs[j];
    for (int k = 8; k >= 0; k--) {
      digits[total + k] = (char)('0' + limb % 10u);
      limb /= 10u;
    }
    total += 9;
  }
  *exponent = binary >= 0 ? total : total + binary;
  while (total > 1 && digits[total - 1] == '0') {
    total--;
  }
  return total;
}

/* Rounds the exact digits of 0.d1d2...dn * 10^*exponent to KEEP digits,
 * ties to even, as C's printf does in the default rounding mode. KEEP may
 * be zero or negative when the rounding position lies left of the first
 * digit. Returns the new count, at most max(KEEP, 1); a carry out of the
 * first digit raises *exponent. A count of zero means the value rounded
 * to zero. */
static inline int ziran_round_digits(char *digits, int count, int keep, int *exponent) {
  if (keep >= count) {
    return count;
  }
  int up;
  if (keep < 0) {
    up = 0;
  } else {
    int next = digits[keep] - '0';
    int rest = 0;
    for (int i = keep + 1; i < count; i++) {
      rest |= digits[i] != '0';
    }
    int odd = keep > 0 && ((digits[keep - 1] - '0') & 1);
    up = next > 5 || (next == 5 && (rest || odd));
  }
  if (keep <= 0) {
    if (!up) {
      return 0;
    }
    digits[0] = '1';
    *exponent += 1 - keep;
    return 1;
  }
  count = keep;
  if (up) {
    int i = count - 1;
    while (i >= 0 && digits[i] == '9') {
      digits[i--] = '0';
    }
    if (i >= 0) {
      digits[i]++;
    } else {
      digits[0] = '1';
      count = 1;
      ++*exponent;
    }
  }
  while (count > 1 && digits[count - 1] == '0') {
    count--;
  }
  return count;
}
#endif
