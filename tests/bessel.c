#include "../ziran_bessel.h"
#include <assert.h>

/* The nonzero reference values also appear in Formula's independently
 * evaluated mpmath fixtures. Check relative error even for small results. */
static void check(double x, unsigned n, char kind, double expected) {
  double result = ziran_bessel(x, n, kind);
  assert(fabs(result - expected) <= 2e-13 * fabs(expected));
}

int main(void) {
  check(0, 0, 'J', 1);
  check(0, 1000000, 'J', 0);
  check(1, 0, 'J', 0.7651976865579666);
  check(2, 1, 'J', 0.5767248077568734);
  check(4, 8, 'J', 0.004028667820819004);
  check(20, 3, 'J', -0.09890139456044968);
  check(1, 0, 'Y', 0.08825696421567696);
  check(2, 1, 'Y', -0.10703243154093755);
  check(4, 8, 'Y', -11.471091976491046);
  check(20, 3, 'Y', 0.1496732627133941);
  check(1, 0, 'K', 0.42102443824070833);
  check(2, 1, 'K', 0.13986588181652243);
  check(4, 8, 'K', 5.693178536191547);
  check(20, 3, 'K', 7.148966692015484e-10);
  check(2, 2147483648u, 'J', 0);
  assert(isnan(ziran_bessel(-1, 2, 'J')));
  assert(isnan(ziran_bessel(0, 1, 'Y')));
  assert(isnan(ziran_bessel(0, 1, 'K')));
  assert(isnan(ziran_bessel(1, 2, '?')));
  assert(isnan(ziran_bessel(INFINITY, 2, 'J')));
  return 0;
}
