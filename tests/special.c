#include "../special.h"
#include <assert.h>

int main(void) {
  assert(ziran_special_fraction(-12) == -0.75 && ziran_special_exponent(-12) == 4);
  assert(ziran_special_bits32(-1.5) == 3217031168.0);
  assert(ziran_special_from32(1065353216) == 1);
  assert(ziran_special_from64(ziran_special_bits64(-3.25)) == -3.25);
  assert(fabs(ziran_special_cylinder(-1, 1, 0) + 0.4400505857449335) < 1e-14);
  assert(fabs(ziran_special_cylinder(0, 1, 1) - 0.08825696421567696) < 1e-14);
  assert(isnan(ziran_special_inverse_erf(2)));
  assert(isinf(ziran_special_inverse_erfc(0)));
  for (int i = -99; i < 100; i++) {
    double x = i / 100.0;
    assert(fabs(erf(ziran_special_inverse_erf(x)) - x) < 1e-14);
    assert(fabs(erfc(ziran_special_inverse_erfc(1 + x)) - 1 - x) < 1e-14);
  }
  return 0;
}
