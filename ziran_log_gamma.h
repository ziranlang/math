#include <math.h>
#ifndef ZIRAN_LOG_GAMMA_H
#define ZIRAN_LOG_GAMMA_H

/* DLMF 5.7.3. Evaluate log Gamma(2+z) for |z| <= 1/2. The linear term
 * is 1 - Euler's constant. Subsequent coefficients are (-1)^k (zeta(k)-1)/k,
 * rounded to binary64 from 100 decimal digits. The omitted tail is below
 * 2^-63. Keeping z as a factor preserves the zero at 2. */
static inline double ziran_log_gamma_two(double z) {
  static const double coefficients[] = {
      0.42278433509846713,     0.3224670334241132,     -0.0673523010531981,
      0.020580808427784546,    -0.007385551028673986,  0.0028905103307415234,
      -0.001192753911703261,   0.0005096695247430425,  -0.00022315475845357939,
      9.945751278180853e-05,   -4.492623673813314e-05, 2.050721277567069e-05,
      -9.439488275268397e-06,  4.374866789907488e-06,  -2.039215753801366e-06,
      9.55141213040742e-07,    -4.492469198764566e-07, 2.1207184805554665e-07,
      -1.0043224823968099e-07, 4.7698101693639804e-08, -2.2711094608943164e-08,
      1.0838659214896955e-08,  -5.183475041970047e-09, 2.4836745438024785e-09,
      -1.1921401405860912e-09, 5.731367241678862e-10,  -2.7595228851242334e-10,
      1.330476437424449e-10,   -6.4229645638381e-11,
  };
  int i = sizeof coefficients / sizeof coefficients[0] - 1;
  double sum = coefficients[i];
  while (i > 0) {
    sum = coefficients[--i] + z * sum;
  }
  return z * sum;
}

/* fdlibm e_lgamma_r.c approximations around 1 and the minimum. */
/*
 * ====================================================
 * Copyright (C) 1993 by Sun Microsystems, Inc. All rights reserved.
 *
 * Developed at SunSoft, a Sun Microsystems, Inc. business.
 * Permission to use, copy, modify, and distribute this
 * software is freely granted, provided that this notice
 * is preserved.
 * ====================================================
 *
 */
static inline double ziran_log_gamma_small(double x) {
  /* Apply the recurrence without first rounding x+1. */
  int shift = x < 0x1.ccccdp-1;
  double scale = shift ? -log(x) : 0;
  double y = shift ? x : x - 1;
  if (y < 0x1.da661p-3) {
    double p = y * (-7.72156649015328655494e-02 +
                    y * (6.32827064025093366517e-01 +
                         y * (1.45492250137234768737e+00 +
                              y * (9.77717527963372745603e-01 +
                                   y * (2.28963728064692451092e-01 +
                                        y * 1.33810918536787660377e-02)))));
    double q = 1 + y * (2.45597793713041134822e+00 +
                        y * (2.12848976379893395361e+00 +
                             y * (7.69285150456672783825e-01 +
                                  y * (1.04222645593369134254e-01 +
                                       y * 3.21709242282423911810e-03))));
    return scale + (p / q - 0.5 * y);
  }
  if (y < 0x1.76944p-1) {
    const double minimum = 1.46163214496836224576e+00;
    y = x - (minimum - shift);
    double z = y * y, w = z * y;
    double p =
        (4.83836122723810047042e-01 +
         w * (-3.27885410759859649565e-02 +
              w * (6.10053870246291332635e-03 + w * (-1.40346469989232843813e-03 +
                                                     w * 3.15632070903625950361e-04))));
    double q = (-1.47587722994593911752e-01 +
                w * (1.79706750811820387126e-02 +
                     w * (-3.68452016781138256760e-03 +
                          w * (8.81081882437654011382e-04 +
                               w * -3.12754168375120860518e-04))));
    double r =
        (6.46249402391333854778e-02 +
         w * (-1.03142241298341437450e-02 +
              w * (2.25964780900612472250e-03 + w * (-5.38595305356740546715e-04 +
                                                     w * 3.35529192635519073543e-04))));
    double correction = z * p - (-3.63867699703950536541e-18 - w * (q + y * r));
    return scale + (-1.21486290535849611461e-01 + correction);
  }
  return scale + ziran_log_gamma_two(shift ? x - 1 : x - 2);
}
#endif
