#ifndef ZIRAN_SPECIAL_H
#define ZIRAN_SPECIAL_H
/* Scalar functions for compiled language frontends. */
#include "ziran_bessel.h"
#include <math.h>
#include <stdint.h>

/* AS 241 rational approximations adapted from Go 1.27.4, src/math/erfinv.go.
 * Copyright 2017 The Go Authors. All rights reserved. See LICENSE (BSD-3-Clause).
 * Keep the original input near zero, and the complement in the tails. */
static inline double ziran_special_inverse_center(double x) {
  double r = 0.180625 - 0.25 * x * x;
  double num = 8.8709406962545514830200e2;
  double den = 5.2264952788528545610e3;
  num = num * r + 1.1819493347062294404278e4;
  den = den * r + 2.8729085735721942674e4;
  num = num * r + 2.3782041382114385731252e4;
  den = den * r + 3.9307895800092710610e4;
  num = num * r + 1.6235862515167575384252e4;
  den = den * r + 2.1213794301586595867e4;
  num = num * r + 4.8548868893843886794648e3;
  den = den * r + 5.3941960214247511077e3;
  num = num * r + 6.9706266534389598238465e2;
  den = den * r + 6.8718700749205790830e2;
  num = num * r + 4.7072688112383978012285e1;
  den = den * r + 4.2313330701600911252e1;
  num = num * r + 1.1975323115670912564578e0;
  den = den * r + 1.0000000000000000000e0;
  return x * (num / den);
}

/* p is the positive tail probability erfc(y). Using log(2) - log(p)
 * avoids underflow in p/2 for the smallest binary64 subnormal. */
static inline double ziran_special_inverse_tail(double p) {
  if (!(p > 0)) {
    return p == 0 ? INFINITY : NAN;
  }
  double r = sqrt(0.69314718055994530942 - log(p));
  if (r <= 5) {
    r -= 1.6;
    double num = 7.74545014278341407640e-4;
    double den = 1.4859850019840355905497876e-9;
    num = num * r + 2.27238449892691845833e-2;
    den = den * r + 7.7441459065157709165577218e-4;
    num = num * r + 2.41780725177450611770e-1;
    den = den * r + 2.1494160384252876777097297e-2;
    num = num * r + 1.27045825245236838258e0;
    den = den * r + 2.0945065210512749128288442e-1;
    num = num * r + 3.64784832476320460504e0;
    den = den * r + 9.7547832001787427186894837e-1;
    num = num * r + 5.76949722146069140550e0;
    den = den * r + 2.3707661626024532365971225e0;
    num = num * r + 4.63033784615654529590e0;
    den = den * r + 2.9036514445419946173133295e0;
    num = num * r + 1.42343711074968357734e0;
    den = den * r + 1.4142135623730950488016887e0;
    return num / den;
  }
  r -= 5;
  double num = 2.01033439929228813265e-7;
  double den = 2.891024605872965461538222e-15;
  num = num * r + 2.71155556874348757815e-5;
  den = den * r + 2.010321207683943062279931e-7;
  num = num * r + 1.24266094738807843860e-3;
  den = den * r + 2.611088405080593625138020e-5;
  num = num * r + 2.65321895265761230930e-2;
  den = den * r + 1.112800997078859844711555e-3;
  num = num * r + 2.96560571828504891230e-1;
  den = den * r + 2.103693768272068968719679e-2;
  num = num * r + 1.78482653991729133580e0;
  den = den * r + 1.936480946950659106176712e-1;
  num = num * r + 5.46378491116411436990e0;
  den = den * r + 8.482908416595164588112026e-1;
  num = num * r + 6.65790464350110377720e0;
  den = den * r + 1.414213562373095048801689e0;
  return num / den;
}

static inline double ziran_special_inverse_erf(double x) {
  if (fabs(x) <= 0.85) {
    return ziran_special_inverse_center(x);
  }
  return copysign(ziran_special_inverse_tail(1 - fabs(x)), x);
}

static inline double ziran_special_inverse_erfc(double x) {
  if (x >= 0.15 && x <= 1.85) {
    return ziran_special_inverse_center(1 - x);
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
