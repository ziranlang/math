#ifndef ZIRAN_MATH_DECIMAL_H
#define ZIRAN_MATH_DECIMAL_H

#include "digits.h"

/* Exact decimal-to-binary64 rounding, independent of values, syntax and locale.
 * Every binary64 rounding boundary has fewer than 1100 significant decimal
 * digits. A longer input therefore needs only a sticky bit after that prefix.
 * The largest denominator is 10^1423; 160 limbs also accommodate binary scaling.
 * Reuses the math core's caller-owned integer operations, never host strtod. */
#define ZIRAN_DECIMAL_DIGITS 1100
#define ZIRAN_DECIMAL_LIMBS 160

typedef union {
  ZiranBigInt value;
  unsigned char storage[sizeof(ZiranBigInt) + ZIRAN_DECIMAL_LIMBS * sizeof(uint32_t)];
} ZiranDecimalInteger;

/* An unsigned integer in base 2, 8 or 16. Keep 53 bits plus guard/sticky,
 * validating the entire input even after the magnitude has overflowed. */
static inline double ziran_radix_integer(const char *digits, size_t count,
                                         unsigned width) {
  if (!count || (width != 1 && width != 3 && width != 4)) {
    return NAN;
  }
  uint64_t mantissa = 0;
  unsigned bits = 0;
  int guard = 0, sticky = 0;
  for (size_t i = 0; i < count; i++) {
    unsigned digit = ziran_bigint_digit((unsigned char)digits[i]);
    if (digit >= (1u << width)) {
      return NAN;
    }
    for (unsigned k = width; k--;) {
      unsigned bit = (digit >> k) & 1;
      if (!bits && !bit) {
        continue;
      }
      if (bits < 1025) {
        bits++;
      }
      if (bits <= 53) {
        mantissa = (mantissa << 1) | bit;
      } else if (bits == 54) {
        guard = (int)bit;
      } else {
        sticky |= (int)bit;
      }
    }
  }
  if (bits > 1024) {
    return INFINITY;
  }
  if (guard && (sticky || (mantissa & 1))) {
    mantissa++;
  }
  return ldexp((double)mantissa, bits > 53 ? (int)bits - 53 : 0);
}

static inline int ziran_decimal_bits(const ZiranBigInt *v) {
  uint32_t high = v->words[v->n - 1];
  int bits = 0;
  while (high) {
    high >>= 1;
    bits++;
  }
  return (int)(32 * (v->n - 1)) + bits;
}

/* Nonempty ASCII digits times 10^exponent; leading zeroes are accepted.
 * The caller validates the digit alphabet and handles sign and special values. */
static inline double ziran_decimal(const char *digits, size_t count, int64_t exponent) {
  while (count && *digits == '0') {
    digits++;
    count--;
  }
  if (!count) {
    return 0;
  }
  if (exponent > 308) {
    return INFINITY;
  }
  int64_t adjusted = exponent + (int64_t)count - 1;
  if (adjusted > 308) {
    return INFINITY;
  }
  if (adjusted < -324) {
    return 0;
  }
  size_t kept = count < ZIRAN_DECIMAL_DIGITS ? count : ZIRAN_DECIMAL_DIGITS;
  int sticky = 0;
  for (size_t i = kept; i < count; i++) {
    sticky |= digits[i] != '0';
  }
  ZiranDecimalInteger numerator = {0}, denominator = {0}, scratch = {0};
  ZiranBigInt *n = &numerator.value, *d = &denominator.value;
  ziran_bigint_set_u64(d, 1, 0);
  for (size_t i = 0; i < kept; i++) {
    ziran_bigint_scale(n, 10, (uint32_t)(digits[i] - '0'));
  }
  int scale = (int)(adjusted - (int64_t)kept + 1);
  ziran_digits_power10(scale >= 0 ? n : d, (unsigned)(scale >= 0 ? scale : -scale));
  int binary = ziran_decimal_bits(n) - ziran_decimal_bits(d);
  memcpy(&scratch, binary >= 0 ? &denominator : &numerator, sizeof scratch);
  ziran_digits_shift(&scratch.value, (unsigned)(binary >= 0 ? binary : -binary));
  if ((binary >= 0 ? ziran_bigint_magnitude(n, &scratch.value)
                   : ziran_bigint_magnitude(&scratch.value, d)) < 0) {
    binary--;
  }
  int unit = binary < -1022 ? -1074 : binary - 52;
  ziran_digits_shift(unit < 0 ? n : d, (unsigned)(unit < 0 ? -unit : unit));
  uint64_t quotient = 0;
  for (int bit = 52; bit >= 0; bit--) {
    memcpy(&scratch, &denominator, sizeof scratch);
    ziran_digits_shift(&scratch.value, (unsigned)bit);
    if (ziran_bigint_magnitude(n, &scratch.value) >= 0) {
      ziran_bigint_subtract_magnitude(n, &scratch.value);
      quotient |= UINT64_C(1) << bit;
    }
  }
  ziran_digits_shift(n, 1);
  int halfway = ziran_bigint_magnitude(n, d);
  if (halfway > 0 || (halfway == 0 && (sticky || (quotient & 1)))) {
    quotient++;
  }
  return ldexp((double)quotient, unit);
}

#endif
