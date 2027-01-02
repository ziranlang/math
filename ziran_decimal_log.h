#include <math.h>
#ifndef ZIRAN_DECIMAL_LOG_H
#define ZIRAN_DECIMAL_LOG_H

/* Split log10(2) as in Sun fdlibm. Choose the exponent toward zero so
 * log(fraction) and the exponent have the same sign. The high part has
 * enough trailing zeros for multiplication by any binary64 exponent.
 * The caller handles nonpositive and nonfinite inputs. */
static inline double ziran_decimal_log(double x) {
  int exponent;
  double fraction = frexp(x, &exponent);
  if (exponent > 0) {
    fraction *= 2;
    --exponent;
  }
  double scaled = log(fraction) * 0x1.bcb7b1526e50ep-2;
  double low = exponent * 0x1.9fef311f12b36p-42 + scaled;
  return exponent * 0x1.34413509f6000p-2 + low;
}
#endif
