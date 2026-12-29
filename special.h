#ifndef ZIRAN_SPECIAL_H
#define ZIRAN_SPECIAL_H
/* Scalar functions for compiled language frontends. */
#include "ziran_bessel.h"
#include <math.h>
#include <stdint.h>

/* Invert the positive tail directly to avoid cancellation near 1. */
static inline double ziran_special_inverse_tail(double p) {
  if (p == 0) {
    return INFINITY;
  }
  if (p == 1) {
    return 0;
  }
  if (!(p > 0 && p < 1)) {
    return NAN;
  }
  double l = 0, h = 28;
  for (int k = 0; k < 64; k++) {
    double m = (l + h) * 0.5;
    if (m == l || m == h) {
      break;
    }
    if (erfc(m) > p) {
      l = m;
    } else {
      h = m;
    }
  }
  return (l + h) * 0.5;
}

static inline double ziran_special_inverse_erf(double x) {
  if (fabs(x) < 0.5) {
    double y = x * 0.886226925452758;
    for (int i = 0; i < 5; i++) {
      y += (x - erf(y)) * 0.886226925452758 * exp(y * y);
    }
    return y;
  }
  return copysign(ziran_special_inverse_tail(1 - fabs(x)), x);
}

static inline double ziran_special_inverse_erfc(double x) {
  if (x > 0.5 && x < 1.5) {
    return ziran_special_inverse_erf(1 - x);
  }
  return x > 1 ? -ziran_special_inverse_tail(2 - x) : ziran_special_inverse_tail(x);
}

static inline double ziran_special_cylinder(double order, double x, double second) {
  if (isnan(x) || (second && x < 0)) {
    return NAN;
  }
  unsigned n = (unsigned)fabs(order);
  double sign = (n % 2 && ((order < 0) != (x < 0))) ? -1 : 1;
  if (isinf(x)) {
    return 0;
  }
  if (second && x == 0) {
    return -sign * INFINITY;
  }
  return sign * ziran_bessel(fabs(x), n, second ? 'Y' : 'J');
}

static inline double ziran_special_fraction(double x) {
  int e;
  return frexp(x, &e);
}

static inline double ziran_special_exponent(double x) {
  int e = 0;
  frexp(x, &e);
  return isfinite(x) ? e : 0;
}

static inline double ziran_special_scale(double x, double e) {
  return ldexp(x, (int)e);
}

static inline double ziran_special_step32(double x, double y) {
  return nextafterf((float)x, (float)y);
}

static inline double ziran_special_bits32(double x) {
  union {
    float f;
    uint32_t u;
  } bits;

  bits.f = (float)x;
  return bits.u;
}

static inline double ziran_special_from32(double x) {
  union {
    float f;
    uint32_t u;
  } bits;

  bits.u = (uint32_t)x;
  return bits.f;
}

static inline double ziran_special_bits64(double x) {
  union {
    double f;
    uint64_t u;
  } bits;

  bits.f = x;
  return (double)bits.u;
}

static inline double ziran_special_from64(double x) {
  union {
    double f;
    uint64_t u;
  } bits;

  bits.u = (uint64_t)x;
  return bits.f;
}

#endif
