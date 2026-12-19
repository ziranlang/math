/* Exact finite binary64 sums. Caller-owned C99 storage; no runtime or host.
 * Extracted from Ziran's BSD-3-Clause implementation. */
#ifndef ZIRAN_MATH_SUM_H
#define ZIRAN_MATH_SUM_H

#include <float.h>
#include <math.h>
#include <stdint.h>
#include <string.h>

/* Every finite binary64 is a multiple of 2^-1074. 68 words hold the
 * magnitudes of up to UINT64_MAX inputs without intermediate overflow. */
#define ZIRAN_SUM_WORDS 68
/* Require an eight-byte IEEE binary64 representation before copying bits.
 * Integer and double storage must use the same byte order. ZX guarantees this;
 * this header also compiles independently on ordinary IEEE C99 hosts. */
typedef char
    ZiranSumBinary64[(sizeof(double) == 8 && sizeof(uint64_t) == 8 && FLT_RADIX == 2 &&
                      DBL_MANT_DIG == 53 && DBL_MAX_EXP == 1024 && DBL_MIN_EXP == -1021)
                         ? 1
                         : -1];

typedef struct {
  uint32_t positive[ZIRAN_SUM_WORDS], negative[ZIRAN_SUM_WORDS];
  uint64_t count;
} ZiranSum;

static inline void ziran_sum_init(ZiranSum *sum) {
  memset(sum, 0, sizeof *sum);
}

static inline void ziran_sum_significand(uint32_t *words, uint64_t value,
                                         unsigned shift) {
  size_t at = shift / 32;
  unsigned offset = shift % 32;
  uint64_t carry = 0;
  while (value || carry) {
    uint64_t part = (uint64_t)(uint32_t)value << offset;
    uint64_t sum = words[at] + (uint64_t)(uint32_t)part + carry;
    words[at++] = (uint32_t)sum;
    carry = (part >> 32) + (sum >> 32);
    value >>= 32;
  }
}

/* Reject nonfinite inputs and capacity overflow without changing the sum.
 * Adapters choose their own infinity/NaN/error and input-count policies. */
static inline int ziran_sum_add(ZiranSum *sum, double value) {
  if (!isfinite(value) || sum->count == UINT64_MAX) {
    return 0;
  }
  uint64_t bits;
  memcpy(&bits, &value, sizeof bits);
  unsigned exponent = (unsigned)((bits >> 52) & 2047);
  uint64_t significand = bits & ((UINT64_C(1) << 52) - 1);
  if (exponent) {
    significand |= UINT64_C(1) << 52;
  }
  ziran_sum_significand(bits >> 63 ? sum->negative : sum->positive, significand,
                        exponent ? exponent - 1 : 0);
  sum->count++;
  return 1;
}

/* Round once to nearest, ties to even. Exact zero takes the caller's
 * explicit sign. Reading the result leaves the accumulator reusable. */
static inline double ziran_sum_result(const ZiranSum *sum, int negative_zero) {
  const uint32_t *pos = sum->positive, *neg = sum->negative;
  uint32_t difference[ZIRAN_SUM_WORDS];
  int top = ZIRAN_SUM_WORDS - 1;
  while (top >= 0 && pos[top] == neg[top]) {
    top--;
  }
  if (top < 0) {
    return negative_zero ? -0. : 0.;
  }
  int negative = neg[top] > pos[top];
  const uint32_t *larger = negative ? neg : pos, *smaller = negative ? pos : neg;
  uint64_t borrow = 0;
  for (int i = 0; i <= top; ++i) {
    uint64_t rest = (uint64_t)larger[i] - smaller[i] - borrow;
    difference[i] = (uint32_t)rest;
    borrow = rest >> 63;
  }
  int bit = 32 * top + 31;
  while (!(difference[bit / 32] & (UINT32_C(1) << (bit % 32)))) {
    bit--;
  }
  int discarded = bit > 52 ? bit - 52 : 0;
  uint64_t significant = 0;
  for (; bit >= discarded; bit--) {
    significant = (significant << 1) | ((difference[bit / 32] >> (bit % 32)) & 1);
  }
  if (bit >= 0 && ((difference[bit / 32] >> (bit % 32)) & 1)) {
    /* Halfway results round to an even significand. */
    int sticky = significant & 1;
    for (--bit; !sticky && bit >= 0; --bit) {
      sticky = (difference[bit / 32] >> (bit % 32)) & 1;
    }
    significant += sticky;
  }
  double result = ldexp((double)significant, discarded - 1074);
  return negative ? -result : result;
}

#endif
