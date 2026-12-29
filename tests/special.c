#include "../special.h"
#include <assert.h>
#include <float.h>

static void inverse_tests(void) {
  /* Evaluated at exact binary64 inputs with mpmath 1.3.0, 380 decimal digits. */
  const double tails[][2] = {
      {0x1p-1074, 27.21329321081295},
      {1e-310, 26.644806559364763},
      {1e-300, 26.209469960516124},
      {1e-100, 15.065574702592645},
      {1e-20, 6.601580622355143},
      {1e-15, 5.675846347467647},
      {2.7775887729928042e-11, 4.707849521913033},
      {0.15, 1.0179024648320276},
      {0.5, 0.4769362762044699},
      {0.85, 0.13372692166481973},
      {0.9999999999999999, 9.839095376804142e-17},
      {1.9999999999999998, -5.805018683193453},
  };
  for (unsigned i = 0; i < sizeof tails / sizeof tails[0]; ++i) {
    double expected = tails[i][1];
    double result = ziran_special_inverse_erfc(tails[i][0]);
    assert(fabs(result - expected) <= 5 * DBL_EPSILON * fabs(expected));
  }
  assert(signbit(ziran_special_inverse_erf(-0.0)));
  assert(ziran_special_inverse_erf(-1) == -INFINITY);
  assert(ziran_special_inverse_erf(1) == INFINITY);
  assert(ziran_special_inverse_erfc(0) == INFINITY);
  assert(ziran_special_inverse_erfc(2) == -INFINITY);
  assert(isnan(ziran_special_inverse_erfc(-1)));
  assert(isnan(ziran_special_inverse_erfc(3)));
  assert(isnan(ziran_special_inverse_erf(NAN)));
  assert(isnan(ziran_special_inverse_erfc(NAN)));
}

int main(void) {
  inverse_tests();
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
