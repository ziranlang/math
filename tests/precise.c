#include "../ziran_precise.h"
#include <assert.h>
#include <float.h>

int main(void) {
  /* mpmath at 100 decimal digits, including ties in the angle reduction. */
  const double pairs[][4] = {
      {0x1.8000000000000p-1, 0x1.c000000000000p+0, 0x1.9e9bf3d20dc71p-2,
       0x1.e768d399dc470p+0},
      {0x1.0000000000000p-2, 0x1.4000000000000p+0, 0x1.94441f8f7260bp-3,
       0x1.465655f122ff6p+0},
      {0x1.3333333333333p-2, 0x1.4cccccccccccdp+0, 0x1.d07bea194b991p-3,
       0x1.558bedfaf6cfap+0},
      {-0x1.0000000000000p+0, 0x1.0000000000000p+5, -0x1.ffd55bba97625p-6,
       0x1.001ffe003ff60p+5},
      {0x1.8000000000000p+1, -0x1.0000000000000p+5, 0x1.8628a93141590p+1,
       0x1.011f5eb541470p+5},
      {-0x1.f000000000000p+4, -0x1.0000000000000p+5, -0x1.2f9fdd46e309ap+1,
       0x1.646d3ce7384f6p+5},
      {0x1.4000000000000p+2, 0x1.8000000000000p+1, 0x1.07c6c6947a6a8p+0,
       0x1.752e50db3a3a2p+2},
      {-0x1.2000000000000p+3, 0x1.0000000000000p+1, -0x1.5a25052114e60p+0,
       0x1.2706821902e9ap+3},
      {0x1.87e92154ef7acp-665, 0x1.e9e369aa2b597p-662, 0x1.983e282e2cc4cp-4,
       0x1.ec54e8f35e267p-662},
      {0x1.4e718d7d7625ap+664, -0x1.4e718d7d7625ap+664, 0x1.2d97c7f3321d2p+1,
       0x1.d8f9811335b57p+664},
      {0x1.56e1fc2f8f359p-997, 0x1.7e43c8800759cp+996, 0x0.0p+0,
       0x1.7e43c8800759cp+996},
      {0x1.7e43c8800759cp+996, 0x1.56e1fc2f8f359p-997, 0x1.921fb54442d18p+0,
       0x1.7e43c8800759cp+996},
      {0x0.0000000000003p-1022, 0x0.0000000000004p-1022, 0x1.4978fa3269ee1p-1,
       0x0.0000000000005p-1022},
  };
  for (unsigned i = 0; i < sizeof pairs / sizeof pairs[0]; ++i) {
    double y = pairs[i][0], x = pairs[i][1];
    assert(ziran_precise_atan2(y, x) == pairs[i][2]);
    assert(ziran_precise_hypot(y, x) == pairs[i][3]);
  }
  const double pi = 0x1.921fb54442d18p+1;
  assert(ziran_precise_atan2(-0.0, -0.0) == -pi);
  assert(signbit(ziran_precise_atan2(-0.0, 1)));
  assert(ziran_precise_atan2(INFINITY, -INFINITY) == 3 * pi / 4);
  assert(ziran_precise_atan2(-1, 0) == -pi / 2);
  assert(isnan(ziran_precise_atan2(NAN, 1)));
  assert(isinf(ziran_precise_hypot(NAN, INFINITY)));
  assert(isinf(ziran_precise_hypot(DBL_MAX, DBL_MAX)));
  assert(ziran_precise_hypot(DBL_MAX, 1) == DBL_MAX);
  assert(!signbit(ziran_precise_hypot(-0.0, -0.0)));
  assert(signbit(ziran_precise_tanh(-0.0)));
  assert(ziran_precise_tanh(-INFINITY) == -1);
  assert(isnan(ziran_precise_tanh(NAN)));
  assert(ziran_precise_tanh(0.3) == 0x1.2a4dda7d914fap-2);
  assert(ziran_precise_tanh(-0.625) == -0x1.1bf47eabb8f95p-1);
  assert(ziran_precise_tanh(1.0) == 0x1.85efab514f394p-1);
  assert(ziran_precise_tanh(2.0) == 0x1.ed9505e1bc3d4p-1);
  assert(ziran_precise_tanh(10.0) == 0x1.ffffffdc96f35p-1);
  assert(ziran_precise_tanh(2.9103830456733704e-11) == 0x1.0000000000000p-35);
  return 0;
}
