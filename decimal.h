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

/* An unsigned integer in base 2, 4, 8, 16 or 32. Keep 53 bits plus guard/sticky,
 * validating the entire input even after the magnitude has overflowed. */
static inline double ziran_radix_integer(const char *digits, size_t count,
                                         unsigned width) {
  if (!count || width < 1 || width > 5) {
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

/* Unsigned base 2, 4, 8, 16 or 32 digits times 2^exponent, rounded to the
 * nearest binary64 with ties to even, including subnormals, underflow to zero
 * and overflow to infinity. The significand keeps 64 bits plus a sticky bit,
 * so rounding happens once at the final precision. Every digit is validated.
 * Callers bound the exponent; |exponent| up to 2^40 cannot overflow. */
static inline double ziran_radix_scaled(const char *digits, size_t count,
                                        unsigned width, int64_t exponent) {
  if (!count || width < 1 || width > 5) {
    return NAN;
  }
  uint64_t mantissa = 0;
  int64_t kept = 0, dropped = 0;
  int sticky = 0;
  for (size_t i = 0; i < count; i++) {
    unsigned digit = ziran_bigint_digit((unsigned char)digits[i]);
    if (digit >= (1u << width)) {
      return NAN;
    }
    for (unsigned k = width; k--;) {
      unsigned bit = (digit >> k) & 1;
      if (!kept && !bit) {
        continue;
      }
      if (kept < 64) {
        mantissa = (mantissa << 1) | bit;
        kept++;
      } else {
        sticky |= (int)bit;
        dropped++;
      }
    }
  }
  if (!kept) {
    return 0;
  }
  /* The value is mantissa * 2^low, plus the sticky bits below 2^low. */
  int64_t low = exponent + dropped, top = low + kept - 1;
  if (top > 1023) {
    return INFINITY;
  }
  int64_t unit = top - 52 < -1074 ? -1074 : top - 52;
  int64_t shift = unit - low;
  if (shift <= 0) {
    return ldexp((double)mantissa, (int)low);
  }
  uint64_t quotient = 0;
  int guard = 0, rest = sticky;
  if (shift < 64) {
    quotient = mantissa >> shift;
    guard = (int)((mantissa >> (shift - 1)) & 1);
    rest |= (mantissa & ((UINT64_C(1) << (shift - 1)) - 1)) != 0;
  } else if (shift == 64) {
    guard = (int)(mantissa >> 63);
    rest |= (mantissa << 1) != 0;
  }
  if (guard && (rest || (quotient & 1))) {
    quotient++;
  }
  return ldexp((double)quotient, (int)unit);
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

/* Under binary64 round-to-nearest-even, both operands are exact through
 * 5^22 and 2^53. A single multiply or divide therefore rounds just once.
 * The caller checks the floating environment and supplies validated digits. */
static inline int ziran_decimal_short(const char *digits, size_t count,
                                      int64_t exponent, double *result) {
  static const double powers[] = {1,    1e1,  1e2,  1e3,  1e4,  1e5,  1e6,  1e7,
                                  1e8,  1e9,  1e10, 1e11, 1e12, 1e13, 1e14, 1e15,
                                  1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22};
  if (count > 16 || exponent < -22 || exponent > 22) {
    return 0;
  }
  uint64_t n = 0;
  for (size_t i = 0; i < count; i++) {
    n = n * 10 + (digits[i] - '0');
  }
  if (n > (UINT64_C(1) << 53)) {
    return 0;
  }
  *result = exponent < 0 ? (double)n / powers[-exponent] : (double)n * powers[exponent];
  return 1;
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
