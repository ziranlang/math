#include "../ziran_decimal_log.h"
#include <assert.h>
#include <float.h>

int main(void) {
  /* Binary64 results from the Linux x86_64 Rust toolchain's log10. */
  const double cases[][2] = {
      {0x1p-1074, -0x1.434e6420f4374p+8},
      {0.1, -1},
      {0.25, -0x1.34413509f79ffp-1},
      {0.75, -0x1.ffbfc2bbc7802p-4},
      {0x1.fffffffffffffp-1, -0x1.bcb7b1526e50ep-55},
      {1, 0},
      {0x1.0000000000001p0, 0x1.bcb7b1526e50dp-54},
      {2, 0x1.34413509f79ffp-2},
      {10, 1},
      {1e22, 22},
      {DBL_MAX, 0x1.34413509f79ffp+8},
  };
  for (unsigned i = 0; i < sizeof cases / sizeof cases[0]; i++) {
    assert(ziran_decimal_log(cases[i][0]) == cases[i][1]);
  }
  return 0;
}
