#include "../sum.h"
#include <assert.h>
#include <float.h>

int main(void) {
  ZiranSum sum;
  ziran_sum_init(&sum);
  assert(ziran_sum_result(&sum, 0) == 0);
  assert(!signbit(ziran_sum_result(&sum, 0)));
  assert(signbit(ziran_sum_result(&sum, 1)));
  assert(ziran_sum_add(&sum, 1e100));
  assert(ziran_sum_add(&sum, 1));
  assert(ziran_sum_add(&sum, -1e100));
  assert(ziran_sum_result(&sum, 0) == 1);
  assert(ziran_sum_result(&sum, 0) == 1);
  assert(ziran_sum_add(&sum, 2));
  assert(ziran_sum_result(&sum, 0) == 3);
  assert(!ziran_sum_add(&sum, INFINITY));
  assert(!ziran_sum_add(&sum, NAN));
  assert(sum.count == 4 && ziran_sum_result(&sum, 0) == 3);

  ziran_sum_init(&sum);
  assert(ziran_sum_add(&sum, DBL_MAX));
  assert(ziran_sum_add(&sum, DBL_MAX));
  assert(isinf(ziran_sum_result(&sum, 0)));
  assert(ziran_sum_add(&sum, -DBL_MAX));
  assert(ziran_sum_result(&sum, 0) == DBL_MAX);
  assert(ziran_sum_add(&sum, -DBL_MAX));
  assert(ziran_sum_result(&sum, 0) == 0);

  ziran_sum_init(&sum);
  assert(ziran_sum_add(&sum, 0x1p-1074));
  assert(ziran_sum_add(&sum, 0x1p-1074));
  assert(ziran_sum_result(&sum, 0) == 0x1p-1073);

  ziran_sum_init(&sum);
  assert(ziran_sum_add(&sum, 1));
  assert(ziran_sum_add(&sum, 0x1p-53));
  assert(ziran_sum_result(&sum, 0) == 1);
  assert(ziran_sum_add(&sum, 0x1p-1074));
  assert(ziran_sum_result(&sum, 0) == 0x1.0000000000001p0);
  sum.count = UINT64_C(9007199254740991);
  assert(ziran_sum_add(&sum, 0));
  assert(sum.count == UINT64_C(9007199254740992));
  sum.count = UINT64_MAX - 1;
  assert(ziran_sum_add(&sum, 0));
  assert(sum.count == UINT64_MAX);
  assert(!ziran_sum_add(&sum, 1));
  assert(ziran_sum_result(&sum, 0) == 0x1.0000000000001p0);
  return 0;
}
