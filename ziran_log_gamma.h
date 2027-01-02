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

/* Positive arguments up to 2.5. Reduce about the nearer zero without
 * rounding x + 1 first or subtracting large Stirling terms near a zero. */
static inline double ziran_log_gamma_small(double x) {
  if (x >= 1.5) {
    return ziran_log_gamma_two(x - 2);
  }
  double z = x < 0.5 ? x : x - 1;
  double value = ziran_log_gamma_two(z) - log1p(z);
  return x < 0.5 ? value - log(x) : value;
}
#endif
