/* Copyright (c) 2026, Waozi. BSD-3-Clause. Extracted from ziran/formula,
 * functions/bessel.c. These functions take nonnegative orders and arguments. */
#include <math.h>
#ifndef ZIRAN_BESSEL_H
#define ZIRAN_BESSEL_H

/* DLMF 10.2.2. For x < 2 the terms decrease. Multiply by the leading
 * factor last so the sum never needs a large factorial or its logarithm. */
static inline double ziran_bessel_j_small(double x, unsigned n) {
  double half = x / 2;
  double term = 1, sum = 1;
  for (int k = 1; k <= 24; k++) {
    term *= -half * half / (k * (n + (double)k));
    double prior = sum;
    sum += term;
    if (sum == prior) {
      break;
    }
  }
  for (unsigned k = 1; k <= n && sum != 0; k++) {
    sum *= half / k;
  }
  return sum;
}

/* DLMF 10.8.2 and 10.31.2. Differentiate the logarithmic series to
 * obtain order one alongside order zero (Y1 = -Y0', K1 = -K0'). */
static inline void ziran_bessel_small_pair(double x, char kind, double *a, double *b) {
  double u = x * x / 4 * (kind == 'K' ? 1 : -1);
  double term = 1, sum = 1, derivative = 0, harmonic = 0, h = 0, dh = 0;
  for (int k = 1; k <= 24; k++) {
    term *= u / (k * k);
    harmonic += 1.0 / k;
    sum += term;
    derivative += 2 * k * term;
    h += harmonic * term;
    dh += 2 * k * harmonic * term;
  }
  double scale = kind == 'K' ? -1 : 1 / acos(0.0);
  double l = log(x) - log(2.0) + 0.57721566490153286;
  *a = scale * (l * sum - h);
  *b = scale * (dh - sum - l * derivative) / x;
}

/* DLMF 10.32.8, 10.27.8. Substitute t = 1 + s^2/z in the integral
 * for K and rotate to z = -ix for J+iY. The even Gaussian integrands
 * admit a trapezoidal sum, with exp(-s^2) below 2e-28 past s = 8.
 * Keep real and imaginary components separate so callers need only math.h. */
static inline void ziran_bessel_large_pair(double x, char kind, double *a, double *b) {
  double zr = 0.5, zi = 0, orr = 0, oi = 0;
  for (int k = 1; k <= 64; k++) {
    double t = k * k / 64.0;
    double v = (t / 2) / x;
    double weight = exp(-t);
    if (kind == 'K') {
      double root = sqrt(1 + v);
      zr += weight / root;
      orr += 2 * t * weight * root;
    } else {
      /* Principal square root of 1 + iv and its reciprocal. */
      double norm = sqrt(1 + v * v);
      double re = sqrt((1 + norm) / 2);
      double im = v / (2 * re);
      zr += weight * re / norm;
      zi -= weight * im / norm;
      orr += 2 * t * weight * re;
      oi += 2 * t * weight * im;
    }
  }
  double scale = sqrt(2 / x) / 8;
  if (kind == 'K') {
    *a = scale * zr;
    *b = scale * orr;
  } else {
    double sine = sin(x), cosine = cos(x);
    scale /= sqrt(2.0) * acos(0.0);
    double re = scale * (cosine + sine);
    double im = scale * (sine - cosine);
    *a = kind == 'J' ? re * zr - im * zi : re * zi + im * zr;
    *b = kind == 'J' ? re * oi + im * orr : im * oi - re * orr;
  }
}

/* DLMF 10.6, 10.29, 10.74. Evaluate J, Y and K at a positive finite x.
 * Handle J at zero by continuity. The caller supplies the domain policy. */
static inline double ziran_bessel(double x, unsigned n, char kind) {
  if (!(x >= 0) || !isfinite(x) || (kind != 'J' && kind != 'Y' && kind != 'K') ||
      (x == 0 && kind != 'J')) {
    return NAN;
  }
  if (kind == 'J' && x < 2) {
    return ziran_bessel_j_small(x, n);
  }
  double a, b;
  if (x < 2) {
    ziran_bessel_small_pair(x, kind, &a, &b);
  } else {
    ziran_bessel_large_pair(x, kind, &a, &b);
  }
  if (kind == 'J' && n > x) {
    /* Recur downwards above the turning point, normalizing against the
     * larger of J0 and J1. A double index accommodates |INT_MIN|. */
    double next = 0, current = 1, target = 0;
    for (double k = n + 32.0 + floor(16 * cbrt(n)); k > 0; k--) {
      if (k == n) {
        target = current;
      }
      double previous = 2 * k / x * current - next;
      next = current;
      current = previous;
      if (fabs(current) > 1e150) {
        next *= 1e-150;
        current *= 1e-150;
        target *= 1e-150;
        if (k <= n && target == 0) {
          return 0;
        }
      }
    }
    return fabs(a) > fabs(b) ? (target / current) * a : (target / next) * b;
  }
  double exponent = kind == 'K' && x >= 2 ? -x : 0;
  for (unsigned k = 1; k < n; k++) {
    if (kind == 'K' && b > 1e150 && exponent < 0) {
      a *= 1e-150;
      b *= 1e-150;
      exponent += 150 * log(10.0);
    }
    double next = 2.0 * k / x * b + (kind == 'K' ? a : -a);
    a = b;
    b = next;
    if (!isfinite(b)) {
      return b;
    }
  }
  double result = n ? b : a;
  return exponent ? exp(log(result) + exponent) : result;
}
#endif
