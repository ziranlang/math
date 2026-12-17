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

/* Writes the shortest digits of a positive finite value as ASCII without a
 * terminator and returns their count (at most 17). The value equals
 * 0.d1d2...dn * 10^*exponent. */
static inline int ziran_shortest_digits(double value, char digits[18], int *exponent) {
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
#endif
