#include <math.h>
#ifndef ZIRAN_ERF_H
#define ZIRAN_ERF_H

/* Rational approximations from fdlibm s_erf.c. */
/*
 * ====================================================
 * Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
 *
 * Developed at SunSoft, a Sun Microsystems, Inc. business.
 * Permission to use, copy, modify, and distribute this
 * software is freely granted, provided that this notice
 * is preserved.
 * ====================================================
 */
static inline double ziran_erf_value(double x, int complement) {
  double a = fabs(x);
  if (isnan(x)) {
    return x;
  }
  if (a < 0x1p-28) {
    double value = (16 * x + 2.05406667352820138106 * x) * 0.0625;
    return complement ? 1 - value : value;
  }
  if (a < 0.84375) {
    double z = x * x, z2 = z * z, z4 = z2 * z2;
    double p = (1.28379167095512558561e-01 + z * -3.25042107247001499370e-01) +
               z2 * (-2.84817495755985104766e-02 + z * -5.77027029648944159157e-03) +
               z4 * -2.37630166566501626084e-05;
    double q = (1 + z * 3.97917223959155352819e-01) +
               z2 * (6.50222499887672944485e-02 + z * 5.08130628187576562776e-03) +
               z4 * (1.32494738004321644526e-04 + z * -3.96022827877536812320e-06);
    double correction = x * (p / q);
    if (!complement) {
      return x + correction;
    }
    return x < 0.25 ? 1 - (x + correction) : 0.5 - ((x - 0.5) + correction);
  }
  if (a < 1.25) {
    double s = a - 1, s2 = s * s, s4 = s2 * s2, s6 = s4 * s2;
    double p = (-2.36211856075265944077e-03 + s * 4.14856118683748331666e-01) +
               s2 * (-3.72207876035701323847e-01 + s * 3.18346619901161753674e-01) +
               s4 * (-1.10894694282396677476e-01 + s * 3.54783043256182359371e-02) +
               s6 * -2.16637559486879084300e-03;
    double q = (1 + s * 1.06420880400844228286e-01) +
               s2 * (5.40397917702171048937e-01 + s * 7.18286544141962662868e-02) +
               s4 * (1.26171219808761642112e-01 + s * 1.36370839120290507362e-02) +
               s6 * 1.19844998467991074170e-02;
    const double base = 8.45062911510467529297e-01;
    if (complement && x > 0) {
      return (1 - base) - p / q;
    }
    double value = copysign(base + p / q, x);
    return complement ? 1 - value : value;
  }
  double tail = 0;
  if (a < 28 && (complement || a < 6)) {
    double t = 1 / (a * a), p, q;
    if (a < 1 / 0.35) {
      p = (-9.86494403484714822705e-03 +
           t * (-6.93858572707181764372e-01 +
                t * (-1.05586262253232909814e+01 +
                     t * (-6.23753324503260060396e+01 +
                          t * (-1.62396669462573470355e+02 +
                               t * (-1.84605092906711035994e+02 +
                                    t * (-8.12874355063065934246e+01 +
                                         t * -9.81432934416914548592e+00)))))));
      q = 1 + t * (1.96512716674392571292e+01 +
                   t * (1.37657754143519042600e+02 +
                        t * (4.34565877475229228821e+02 +
                             t * (6.45387271733267880336e+02 +
                                  t * (4.29008140027567833386e+02 +
                                       t * (1.08635005541779435134e+02 +
                                            t * (6.57024977031928170135e+00 +
                                                 t * -6.04244152148580987438e-02)))))));
    } else {
      p = (-9.86494292470009928597e-03 +
           t * (-7.99283237680523006574e-01 +
                t * (-1.77579549177547519889e+01 +
                     t * (-1.60636384855821916062e+02 +
                          t * (-6.37566443368389627722e+02 +
                               t * (-1.02509513161107724954e+03 +
                                    t * -4.83519191608651397019e+02))))));
      q = 1 + t * (3.03380607434824582924e+01 +
                   t * (3.25792512996573918826e+02 +
                        t * (1.53672958608443695994e+03 +
                             t * (3.19985821950859553908e+03 +
                                  t * (2.55305040643316442583e+03 +
                                       t * (4.74528541206955367215e+02 +
                                            t * -2.24409524465858183362e+01))))));
    }
    /* Split a so the leading square is exact even in the far tail. */
    double hi = floor(a * 0x1p19) * 0x1p-19;
    tail = exp(-hi * hi - 0.5625) * exp((hi - a) * (hi + a) + p / q) / a;
  }
  if (complement) {
    return x < 0 ? 2 - tail : tail;
  }
  return copysign(1 - tail, x);
}
#endif
