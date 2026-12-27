#include "../ziran_matrix4.h"
#include <assert.h>
#include <math.h>

static void check_identity(ZxMat4f m) {
  for (int i = 0; i < 16; ++i) {
    assert(fabsf(m.v[i] - (i % 5 == 0)) < 0.00001f);
  }
}

int main(void) {
  ZxMat4f a = {{2, 0, 0, 0, 0, -4, 0, 0, 0, 0, 3, 0, 4, 5, 6, 1}};
  ZxMat4f b = {{1, -2, 3, 4, 5, -6, 7, 8, -9, 10, 11, -12, 13, 14, -15, 16}};
  assert(zx_mat4f_det(a) == -24);
  assert(zx_mat4f_product(a, b).v[0] == 18);
  assert(zx_mat4f_product(b, a).v[0] == 2);
  ZxMat4f inverse = b;
  assert(zx_mat4f_inverse(inverse, &inverse));
  check_identity(zx_mat4f_product(inverse, b));
  check_identity(zx_mat4f_product(b, inverse));
  assert(zx_mat4f_inverse(a, &inverse));
  check_identity(zx_mat4f_product(a, inverse));
  a.v[5] = 0;
  assert(!zx_mat4f_inverse(a, &b));
  assert(b.v[0] == 1 && b.v[15] == 16);
  assert(!zx_mat4f_inverse(a, &a));
  assert(a.v[0] == 2 && a.v[13] == 5);
  return 0;
}
