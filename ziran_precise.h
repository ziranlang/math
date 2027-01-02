#include <math.h>
#ifndef ZIRAN_PRECISE_H
#define ZIRAN_PRECISE_H

/* The negative exponential retains the small difference from one below
 * unit magnitude. Above one subtract the smaller correction from one. */
static inline double ziran_precise_tanh(double x) {
  double a = fabs(x);
  if (a < 0x1p-28 || isnan(x)) {
    return x;
  }
  if (a >= 20) {
    return copysign(1, x);
  }
  double t = expm1(a < 1 ? -2 * a : 2 * a);
  return copysign(a < 1 ? -t / (t + 2) : 1 - 2 / (t + 2), x);
}

/* Normalize the larger component and apply one Newton correction using
 * the residuals of both squares, their sum and the rounded square root. */
static inline double ziran_precise_hypot(double x, double y) {
  x = fabs(x);
  y = fabs(y);
  if (isinf(x) || isinf(y)) {
    return INFINITY;
  }
  if (isnan(x) || isnan(y)) {
    return x + y;
  }
  if (x < y) {
    double t = x;
    x = y;
    y = t;
  }
  if (!y || y < x * 0x1p-28) {
    return x;
  }
  int e;
  double a = frexp(x, &e), b = scalbn(y, -e);
  double aa = a * a, bb = b * b, s = aa + bb, h = sqrt(s);
  double lo = ((aa - s) + bb) + (fma(a, a, -aa) + fma(b, b, -bb));
  return scalbn(h + (fma(-h, h, s) + lo) / (2 * h), e);
}

/* Reduce the smaller/larger ratio to the nearest multiple of 1/16.
 * Each row holds atan(k/16) and its rounding residual (100 decimal digits).
 * The reduced argument is at most 1/32, so the next omitted term of the
 * alternating series is below 2^-68. Keep the quotient residual through
 * the final addition to avoid rounding the angle to atan(rounded y/x). */
static inline double ziran_precise_atan2(double y, double x) {
  static const double angle[][2] = {
      {0x0.0p+0, 0x0.0p+0},
      {0x1.ff55bb72cfdeap-5, -0x1.c934d86d23f1dp-60},
      {0x1.fd5ba9aac2f6ep-4, -0x1.cd37686760c17p-59},
      {0x1.7b97b4bce5b02p-3, 0x1.347b0b4f881cap-58},
      {0x1.f5b75f92c80ddp-3, 0x1.8ab6e3cf7afbdp-57},
      {0x1.362773707ebccp-2, -0x1.963a544b672d8p-57},
      {0x1.6f61941e4def1p-2, -0x1.c63aae6f6e918p-56},
      {0x1.a64eec3cc23fdp-2, -0x1.24dec1b50b7ffp-56},
      {0x1.dac670561bb4fp-2, 0x1.a2b7f222f65e2p-56},
      {0x1.0657e94db30d0p-1, -0x1.d5b495f6349e6p-56},
      {0x1.1e00babdefeb4p-1, -0x1.928df287a668fp-58},
      {0x1.345f01cce37bbp-1, 0x1.1021137c71102p-55},
      {0x1.4978fa3269ee1p-1, 0x1.2419a87f2a458p-56},
      {0x1.5d58987169b18p-1, 0x1.0028e4bc5e7cap-57},
      {0x1.700a7c5784634p-1, -0x1.8c34d25aadef6p-56},
      {0x1.819d0b7158a4dp-1, -0x1.bf76229d3b917p-56},
      {0x1.921fb54442d18p-1, 0x1.1a62633145c07p-55},
  };
  const double pi = 0x1.921fb54442d18p+1, low = 0x1.1a62633145c07p-53;
  if (isnan(x) || isnan(y)) {
    return x + y;
  }
  if (!y) {
    return copysign(signbit(x) ? pi : 0, y);
  }
  if (!x || (isinf(y) && !isinf(x))) {
    return copysign(pi / 2, y);
  }
  if (isinf(x)) {
    double a = isinf(y) ? pi / 4 : 0;
    return copysign(x < 0 ? pi - a : a, y);
  }
  double a = fabs(x), b = fabs(y);
  int swap = b > a;
  if (swap) {
    double t = a;
    a = b;
    b = t;
  }
  double q = b / a;
  if (q < 0x1p-28) {
    return copysign(swap ? pi / 2 : (x < 0 ? pi : q), y);
  }
  int e;
  a = frexp(a, &e);
  b = scalbn(b, -e);
  double dq = fma(-q, a, b) / a;
  int i = (int)(q * 16 + 0.5);
  double k = i * 0.0625, d = 1 + k * q, t = (q - k) / d, z = t * t;
  double dt = (fma(-t, d, q - k) - t * fma(k, q, 1 - d)) / d;
  double p = -1.0 / 3 + z * (1.0 / 5 + z * (-1.0 / 7 + z * (1.0 / 9 - z / 11)));
  double correction = (angle[i][1] + dq / (1 + q * q)) + (dt + t * z * p);
  double hi = angle[i][0] + t;
  double lo = ((angle[i][0] - hi) + t) + correction;
  if (swap) {
    double v = pi / 2 - hi;
    lo = ((pi / 2 - v) - hi) + (low / 2 - lo);
    hi = v;
  }
  if (x < 0) {
    double v = pi - hi;
    lo = ((pi - v) - hi) + (low - lo);
    hi = v;
  }
  return copysign(hi + lo, y);
}
#endif
