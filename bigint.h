#ifndef ZIRAN_BIGINT_H
#define ZIRAN_BIGINT_H

#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>

/* Arbitrary-precision integers as sign and magnitude in base 2^32 limbs,
 * least significant first. A trimmed value has a nonzero top limb; zero has
 * no limbs and no sign. Every arithmetic step on a limb and its carry fits a
 * uint64_t. Callers allocate each result with at least the capacity named by
 * the function and pass zero-filled storage; the functions never allocate. */
typedef struct {
  size_t n;
  int negative;
  uint32_t words[];
} ZiranBigInt;

enum { ZIRAN_BIGINT_AND, ZIRAN_BIGINT_OR, ZIRAN_BIGINT_XOR };

static inline ZiranBigInt *ziran_bigint_trim(ZiranBigInt *a) {
  while (a->n && !a->words[a->n - 1]) {
    a->n--;
  }
  if (!a->n) {
    a->negative = 0;
  }
  return a;
}

/* Capacity 2. */
static inline ZiranBigInt *ziran_bigint_set_u64(ZiranBigInt *out, uint64_t magnitude,
                                                int negative) {
  out->n = 2;
  out->words[0] = (uint32_t)magnitude;
  out->words[1] = (uint32_t)(magnitude >> 32);
  out->negative = negative;
  return ziran_bigint_trim(out);
}

/* The low 64 bits of the two's-complement expansion. */
static inline uint64_t ziran_bigint_low64(const ZiranBigInt *v) {
  uint64_t bits = v->n ? v->words[0] : 0;
  if (v->n > 1) {
    bits |= (uint64_t)v->words[1] << 32;
  }
  return v->negative ? 0 - bits : bits;
}

/* Digit value of an ASCII digit or letter, or 36 for any other unit. */
static inline unsigned ziran_bigint_digit(unsigned c) {
  if (c >= '0' && c <= '9') {
    return c - '0';
  }
  c |= 32;
  return c >= 'a' && c <= 'z' ? c - 'a' + 10 : 36;
}

static inline unsigned ziran_bigint_digit_bits(unsigned base) {
  unsigned bits = 1;
  while ((1u << bits) < base) {
    bits++;
  }
  return bits;
}

/* Limbs needed for `count` digits in `base` (2..36). */
static inline size_t ziran_bigint_digits_capacity(size_t count, unsigned base) {
  unsigned bits = ziran_bigint_digit_bits(base);
  return count / 32 * bits + (count % 32 * bits + 31) / 32;
}

/* Largest group whose radix fits in one limb. */
static inline unsigned ziran_bigint_group(unsigned base, uint32_t *radix) {
  if (base == 10) {
    *radix = 1000000000u;
    return 9;
  }
  unsigned width = 1;
  *radix = base;
  while (*radix <= UINT32_MAX / base) {
    *radix *= base;
    width++;
  }
  return width;
}

/* Replaces |v| with |v| * factor + addend in place. Needs one spare limb. */
static inline void ziran_bigint_scale(ZiranBigInt *v, uint32_t factor,
                                      uint32_t addend) {
  uint64_t carry = addend;
  for (size_t j = 0; j < v->n; j++) {
    carry += (uint64_t)v->words[j] * factor;
    v->words[j] = (uint32_t)carry;
    carry >>= 32;
  }
  if (carry) {
    v->words[v->n++] = (uint32_t)carry;
  }
}

/* Reads a nonempty run of digits in `base` (2..36). Returns 0 when a unit is
 * not a digit of that base. Capacity ziran_bigint_digits_capacity(n, base). */
static inline int ziran_bigint_parse(ZiranBigInt *out, const uint16_t *s, size_t n,
                                     unsigned base, int negative) {
  out->n = 0;
  out->negative = negative;
  if (!(base & (base - 1))) {
    unsigned width = ziran_bigint_digit_bits(base), bits = 0;
    uint64_t pending = 0;
    while (n) {
      unsigned digit = ziran_bigint_digit(s[--n]);
      if (digit >= base) {
        return 0;
      }
      pending |= (uint64_t)digit << bits;
      bits += width;
      if (bits >= 32) {
        out->words[out->n++] = (uint32_t)pending;
        pending >>= 32;
        bits -= 32;
      }
    }
    if (pending) {
      out->words[out->n++] = (uint32_t)pending;
    }
  } else {
    uint32_t radix;
    unsigned width = ziran_bigint_group(base, &radix);
    /* Only the first group may be short, when the accumulator is zero. */
    size_t take = n % width ? n % width : width;
    while (n) {
      uint32_t group = 0;
      for (size_t i = 0; i < take; i++) {
        unsigned digit = ziran_bigint_digit(*s++);
        if (digit >= base) {
          return 0;
        }
        group = group * base + digit;
      }
      ziran_bigint_scale(out, radix, group);
      n -= take;
      take = width;
    }
  }
  ziran_bigint_trim(out);
  return 1;
}

/* Limbs needed to hold an integral binary64 magnitude. */
static inline size_t ziran_bigint_double_capacity(double magnitude) {
  if (magnitude < 0x1p64) {
    return 2;
  }
  int exponent;
  frexp(magnitude, &exponent);
  return ((size_t)exponent + 31) / 32;
}

/* Converts a finite integral binary64. Larger values already hold the exact
 * significand, so split them into limbs without a decimal intermediate. */
static inline ZiranBigInt *ziran_bigint_from_double(ZiranBigInt *out, double integral) {
  double magnitude = fabs(integral);
  if (magnitude < 0x1p64) {
    return ziran_bigint_set_u64(out, (uint64_t)magnitude, integral < 0);
  }
  out->n = ziran_bigint_double_capacity(magnitude);
  out->negative = integral < 0;
  for (size_t i = out->n; i--;) {
    int shift = 32 * (int)i;
    uint32_t word = (uint32_t)ldexp(magnitude, -shift);
    out->words[i] = word;
    magnitude -= ldexp((double)word, shift);
  }
  return out;
}

/* Converts the magnitude directly to binary64. Keeps the leading 64 bits and
 * rounds the top 53 once, including all lower limbs in a halfway tie. */
static inline double ziran_bigint_to_double(const ZiranBigInt *v) {
  size_t n = v->n;
  if (n <= 2) {
    uint64_t bits = ziran_bigint_low64(v);
    return v->negative ? -(double)(0 - bits) : (double)bits;
  }
  if (n > 32) {
    return v->negative ? -INFINITY : INFINITY;
  }
  int width;
  frexp((double)v->words[n - 1], &width);
  uint64_t high = ((uint64_t)v->words[n - 1] << 32) | v->words[n - 2];
  uint64_t low = v->words[n - 3];
  uint64_t top = (high << (32 - width)) | (low >> width);
  uint64_t significand = top >> 11;
  if (top & 1024) {
    int round_up =
        (top & 1023) || (significand & 1) || (low & ((UINT64_C(1) << width) - 1));
    for (size_t i = 0; !round_up && i < n - 3; i++) {
      round_up = v->words[i] != 0;
    }
    significand += round_up;
  }
  double number = ldexp((double)significand, 32 * (int)(n - 1) + width - 53);
  return v->negative ? -number : number;
}

/* Bytes for ziran_bigint_to_text, including the sign and terminator. */
static inline size_t ziran_bigint_text_capacity(const ZiranBigInt *a) {
  return a->n * 32 + 3;
}

/* Divide a magnitude in place and return the low group of digits. */
static inline uint32_t ziran_bigint_divide_word(uint32_t *words, size_t n,
                                                uint32_t radix) {
  uint64_t rem = 0;
  while (n) {
    uint64_t x = (rem << 32) | words[--n];
    words[n] = (uint32_t)(x / radix);
    rem = x % radix;
  }
  return (uint32_t)rem;
}

/* Writes lowercase digits in `base` (2..36) with a leading '-' for negative
 * values and returns the length. `scratch` holds a->n limbs. */
static inline size_t ziran_bigint_to_text(char *out, uint32_t *scratch,
                                          const ZiranBigInt *a, unsigned base) {
  size_t limbs = a->n, n = 0;
  static const char digits[] = "0123456789abcdefghijklmnopqrstuvwxyz";
  if (limbs <= 1) {
    uint32_t word = limbs ? a->words[0] : 0;
    do {
      out[n++] = digits[word % base];
      word /= base;
    } while (word);
  } else if (!(base & (base - 1))) {
    unsigned width = ziran_bigint_digit_bits(base), bits = 0;
    uint64_t pending = 0;
    for (size_t i = 0; i < limbs; i++) {
      pending |= (uint64_t)a->words[i] << bits;
      bits += 32;
      while (bits >= width) {
        out[n++] = digits[pending & (base - 1)];
        pending >>= width;
        bits -= width;
      }
    }
    if (pending) {
      out[n++] = digits[pending];
    }
    while (n > 1 && out[n - 1] == '0') {
      n--;
    }
  } else {
    uint32_t radix;
    unsigned width = ziran_bigint_group(base, &radix);
    memcpy(scratch, a->words, limbs * sizeof *scratch);
    while (limbs) {
      uint32_t group = base == 10
                           ? ziran_bigint_divide_word(scratch, limbs, 1000000000u)
                           : ziran_bigint_divide_word(scratch, limbs, radix);
      while (limbs && !scratch[limbs - 1]) {
        limbs--;
      }
      /* Preserve zero padding in every group below the most significant. */
      unsigned used = 0;
      do {
        out[n++] = digits[group % base];
        group /= base;
        used++;
      } while (group || (limbs && used < width));
    }
  }
  if (a->negative) {
    out[n++] = '-';
  }
  for (size_t i = 0; i < n / 2; i++) {
    char tmp = out[i];
    out[i] = out[n - 1 - i];
    out[n - 1 - i] = tmp;
  }
  out[n] = 0;
  return n;
}

static inline int ziran_bigint_magnitude(const ZiranBigInt *a, const ZiranBigInt *b) {
  if (a->n != b->n) {
    return a->n > b->n ? 1 : -1;
  }
  for (size_t i = a->n; i--;) {
    if (a->words[i] != b->words[i]) {
      return a->words[i] > b->words[i] ? 1 : -1;
    }
  }
  return 0;
}

static inline int ziran_bigint_compare(const ZiranBigInt *a, const ZiranBigInt *b) {
  if (a->negative != b->negative) {
    return a->negative ? -1 : 1;
  }
  return a->negative ? -ziran_bigint_magnitude(a, b) : ziran_bigint_magnitude(a, b);
}

/* Replaces |a| with |a| - |b|. Requires |a| >= |b|. */
static inline void ziran_bigint_subtract_magnitude(ZiranBigInt *a,
                                                   const ZiranBigInt *b) {
  uint64_t borrow = 0;
  for (size_t i = 0; i < a->n; i++) {
    uint64_t difference = (uint64_t)a->words[i] - (i < b->n ? b->words[i] : 0) - borrow;
    a->words[i] = (uint32_t)difference;
    borrow = difference >> 63;
  }
  ziran_bigint_trim(a);
}

/* a + b, or a - b when `subtract`. Capacity max(a->n, b->n) + 1. */
static inline ZiranBigInt *ziran_bigint_sum(ZiranBigInt *out, const ZiranBigInt *a,
                                            const ZiranBigInt *b, int subtract) {
  int sign = a->negative, other = b->negative ^ subtract;
  if (ziran_bigint_magnitude(a, b) < 0) {
    const ZiranBigInt *tmp = a;
    a = b;
    b = tmp;
    int swap = sign;
    sign = other;
    other = swap;
  }
  if (sign != other) {
    out->n = a->n;
    out->negative = sign;
    memcpy(out->words, a->words, a->n * sizeof *a->words);
    ziran_bigint_subtract_magnitude(out, b);
    return out;
  }
  out->n = a->n + 1;
  out->negative = sign;
  uint64_t carry = 0;
  for (size_t i = 0; i < a->n; i++) {
    carry += (uint64_t)a->words[i] + (i < b->n ? b->words[i] : 0);
    out->words[i] = (uint32_t)carry;
    carry >>= 32;
  }
  out->words[a->n] = (uint32_t)carry;
  return ziran_bigint_trim(out);
}

/* a * b. Capacity a->n + b->n, zero-filled. */
static inline ZiranBigInt *ziran_bigint_product(ZiranBigInt *out, const ZiranBigInt *a,
                                                const ZiranBigInt *b) {
  out->n = a->n + b->n;
  out->negative = a->negative ^ b->negative;
  for (size_t i = 0; i < a->n; i++) {
    uint64_t carry = 0;
    for (size_t j = 0; j < b->n; j++) {
      carry += (uint64_t)a->words[i] * b->words[j] + out->words[i + j];
      out->words[i + j] = (uint32_t)carry;
      carry >>= 32;
    }
    out->words[i + b->n] = (uint32_t)carry;
  }
  return ziran_bigint_trim(out);
}

/* Shift into the division workspace, returning the word above it. */
static inline uint32_t ziran_bigint_normalize(uint32_t *out, const ZiranBigInt *v,
                                              unsigned shift) {
  uint64_t carry = 0;
  for (size_t i = 0; i < v->n; i++) {
    carry |= (uint64_t)v->words[i] << shift;
    out[i] = (uint32_t)carry;
    carry >>= 32;
  }
  return (uint32_t)carry;
}

/* Divide high:u by the normalized n-word divisor v. The incoming partial
 * remainder is smaller than v, so the quotient fits in a single word. */
static inline uint32_t ziran_bigint_quotient_word(uint64_t high, uint32_t *u,
                                                  const uint32_t *v, size_t n) {
  uint64_t digit = ((high << 32) | u[n - 1]) / v[n - 1];
  if (digit > UINT32_MAX) {
    digit = UINT32_MAX;
  }
  uint64_t borrow = 0;
  for (size_t i = 0; i < n; i++) {
    uint64_t product = digit * v[i] + borrow;
    uint32_t low = (uint32_t)product;
    borrow = (product >> 32) + (u[i] < low);
    u[i] -= low;
  }
  /* Ignoring the low divisor words can overestimate by at most two.
   * Each add-back restores one divisor until the subtraction is exact. */
  while (high < borrow) {
    digit--;
    uint64_t carry = 0;
    for (size_t i = 0; i < n; i++) {
      carry += (uint64_t)u[i] + v[i];
      u[i] = (uint32_t)carry;
      carry >>= 32;
    }
    high += carry;
  }
  return (uint32_t)digit;
}

/* Truncating division by a nonzero divisor. The quotient takes the product of
 * the signs and the remainder the dividend's sign. Capacities a->n and
 * b->n + 1, zero-filled. */
static inline void ziran_bigint_divide(ZiranBigInt *quotient, ZiranBigInt *remainder,
                                       const ZiranBigInt *a, const ZiranBigInt *b) {
  size_t n = b->n;
  uint32_t *u = quotient->words, *v = remainder->words;
  if (ziran_bigint_magnitude(a, b) < 0) {
    quotient->n = 0;
    remainder->n = a->n;
    memcpy(v, a->words, a->n * sizeof *v);
  } else if (n == 1) {
    quotient->n = a->n;
    memcpy(u, a->words, a->n * sizeof *u);
    v[0] = ziran_bigint_divide_word(u, a->n, b->words[0]);
    remainder->n = 1;
  } else {
    unsigned shift = 0;
    while ((b->words[n - 1] << shift) < UINT32_C(0x80000000)) {
      shift++;
    }
    ziran_bigint_normalize(v, b, shift);
    uint32_t high = ziran_bigint_normalize(u, a, shift);
    quotient->n = a->n - n + 1;
    /* Keep the next high word in a register and store each quotient word
     * in the slot just vacated by the shrinking partial remainder. */
    for (size_t i = quotient->n; i--;) {
      uint32_t digit = ziran_bigint_quotient_word(high, u + i, v, n);
      high = u[i + n - 1];
      u[i + n - 1] = digit;
    }
    remainder->n = n;
    uint64_t window = high;
    for (size_t i = n; i--;) {
      v[i] = (uint32_t)(window >> shift);
      if (i) {
        window = (window << 32) | u[i - 1];
      }
    }
    memmove(u, u + n - 1, quotient->n * sizeof *u);
  }
  remainder->negative = a->negative;
  quotient->negative = a->negative ^ b->negative;
  ziran_bigint_trim(remainder);
  ziran_bigint_trim(quotient);
}

/* Two's complement of the n limbs in place. */
static inline void ziran_bigint_complement(ZiranBigInt *v) {
  uint64_t carry = 1;
  for (size_t i = 0; i < v->n; i++) {
    carry += (uint32_t)~v->words[i];
    v->words[i] = (uint32_t)carry;
    carry >>= 32;
  }
}

/* The low n limbs of the infinite two's-complement expansion of a.
 * Capacity n, zero-filled. */
static inline ZiranBigInt *ziran_bigint_window(ZiranBigInt *out, const ZiranBigInt *a,
                                               size_t n) {
  out->n = n;
  out->negative = 0;
  memcpy(out->words, a->words, (a->n < n ? a->n : n) * sizeof *a->words);
  if (a->negative) {
    ziran_bigint_complement(out);
  }
  return out;
}

/* Reads the low `width` bits of a two's-complement window as a signed or
 * unsigned integer. A zero width leaves the value unchanged. */
static inline ZiranBigInt *ziran_bigint_decode(ZiranBigInt *v, size_t width,
                                               int is_signed) {
  if (!width) {
    return v;
  }
  uint32_t sign = UINT32_C(1) << ((width - 1) % 32);
  uint32_t mask = sign | (sign - 1);
  if (is_signed && (v->words[v->n - 1] & sign)) {
    ziran_bigint_complement(v);
    v->negative = 1;
  }
  v->words[v->n - 1] &= mask;
  return ziran_bigint_trim(v);
}

/* Limbs for ziran_bigint_shift's result and its scratch window. */
static inline size_t ziran_bigint_shift_capacity(const ZiranBigInt *a, uint32_t count,
                                                 int right) {
  return right ? a->n + 1 : a->n + count / 32 + 2;
}

/* Arithmetic shift by `count` bits; a right shift rounds toward negative
 * infinity. Both buffers hold ziran_bigint_shift_capacity limbs, zero-filled. */
static inline ZiranBigInt *ziran_bigint_shift(ZiranBigInt *out, ZiranBigInt *window,
                                              const ZiranBigInt *a, uint32_t count,
                                              int right) {
  if (!a->n || !count) {
    out->n = a->n;
    out->negative = a->negative;
    memcpy(out->words, a->words, a->n * sizeof *a->words);
    return out;
  }
  if (right && count >= 32 * a->n) {
    return ziran_bigint_set_u64(out, (uint64_t)a->negative, a->negative);
  }
  size_t whole = count / 32, part = count % 32;
  size_t n = ziran_bigint_shift_capacity(a, count, right);
  ZiranBigInt *x = ziran_bigint_window(window, a, n);
  out->n = n;
  out->negative = 0;
  for (size_t i = 0; i < n; i++) {
    if (right) {
      size_t k = i + whole;
      uint32_t fill = a->negative ? UINT32_MAX : 0;
      uint64_t pair = k < n ? x->words[k] : fill;
      pair |= (uint64_t)(k + 1 < n ? x->words[k + 1] : fill) << 32;
      out->words[i] = (uint32_t)(pair >> part);
    } else if (i >= whole) {
      size_t k = i - whole;
      out->words[i] = x->words[k] << part;
      if (k && part) {
        out->words[i] |= x->words[k - 1] >> (32 - part);
      }
    }
  }
  return ziran_bigint_decode(out, n * 32, 1);
}

/* Limbs for ziran_bigint_bitwise's result and its scratch window. The extra
 * sign limb keeps the top bit of the expansion unambiguous. */
static inline size_t ziran_bigint_bitwise_capacity(const ZiranBigInt *a,
                                                   const ZiranBigInt *b) {
  return (a->n > b->n ? a->n : b->n) + 1;
}

/* Two's-complement AND, OR or XOR. Both buffers hold
 * ziran_bigint_bitwise_capacity limbs, zero-filled. */
static inline ZiranBigInt *ziran_bigint_bitwise(ZiranBigInt *out, ZiranBigInt *scratch,
                                                const ZiranBigInt *a,
                                                const ZiranBigInt *b, int op) {
  size_t n = ziran_bigint_bitwise_capacity(a, b);
  ZiranBigInt *x = ziran_bigint_window(out, a, n),
              *y = ziran_bigint_window(scratch, b, n);
  for (size_t i = 0; i < n; i++) {
    uint32_t p = x->words[i], q = y->words[i];
    x->words[i] = op == ZIRAN_BIGINT_AND  ? p & q
                  : op == ZIRAN_BIGINT_OR ? p | q
                                          : p ^ q;
  }
  return ziran_bigint_decode(x, n * 32, 1);
}
#endif
