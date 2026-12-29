#include "special.h"
#include <zx.h>

static double inverse_sinh(double x) {
  return asinh(x);
}

static double hyperbolic_tangent(double x) {
  return tanh(x);
}

static void zx_module_init(void) {
  zxv_export("acosh", zxv_callback(acosh));
  zxv_export("asinh", zxv_callback(inverse_sinh));
  zxv_export("atanh", zxv_callback(atanh));
  zxv_export("cosh", zxv_callback(cosh));
  zxv_export("sinh", zxv_callback(sinh));
  zxv_export("tanh", zxv_callback(hyperbolic_tangent));
  zxv_export("erf", zxv_callback(erf));
  zxv_export("erfc", zxv_callback(erfc));
  zxv_export("inverse_erf", zxv_callback(ziran_special_inverse_erf));
  zxv_export("inverse_erfc", zxv_callback(ziran_special_inverse_erfc));
  zxv_export("cylinder", zxv_callback(ziran_special_cylinder));
  zxv_export("fma", zxv_callback(fma));
  zxv_export("fraction", zxv_callback(ziran_special_fraction));
  zxv_export("exponent", zxv_callback(ziran_special_exponent));
  zxv_export("scale", zxv_callback(ziran_special_scale));
  zxv_export("logb", zxv_callback(logb));
  zxv_export("lgamma", zxv_callback(lgamma));
  zxv_export("tgamma", zxv_callback(tgamma));
  zxv_export("nextafter", zxv_callback(nextafter));
  zxv_export("step32", zxv_callback(ziran_special_step32));
  zxv_export("remainder", zxv_callback(remainder));
  zxv_export("bits32", zxv_callback(ziran_special_bits32));
  zxv_export("bits64", zxv_callback(ziran_special_bits64));
  zxv_export("from32", zxv_callback(ziran_special_from32));
  zxv_export("from64", zxv_callback(ziran_special_from64));
}
