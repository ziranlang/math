#include "../ziran_quaternion.h"
#include <assert.h>

int main(void) {
  ZxQuatf i = {1, 0, 0, 0}, j = {0, 1, 0, 0}, q = {1, -2, 3, 4};
  assert(zx_quatf_product(i, j).z == 1);
  assert(zx_quatf_product(j, i).z == -1);
  assert(zx_quatf_product(i, i).w == -1);
  ZxQuatf p = zx_quatf_product(q, zx_quatf_conjugate(q));
  assert(p.x == 0 && p.y == 0 && p.z == 0 && p.w == 30);
  assert(zx_quatf_dot(q, q) == p.w && zx_quatf_dot(i, j) == 0);
  p = zx_quatf_transform((ZxQuatf){0, 0, 0, 2}, 1, 2, -3);
  assert(p.x == 4 && p.y == 8 && p.z == -12 && p.w == 0);
  q = (ZxQuatf){0.5f, 0.5f, 0.5f, 0.5f};
  p = zx_quatf_transform(q, 2, 3, 4);
  assert(p.x == 4 && p.y == 2 && p.z == 3 && p.w == 0);
  ZxMat3f m = zx_quatf_matrix(q);
  for (int k = 0; k < 9; ++k) {
    assert(m.v[k] == (k == 1 || k == 5 || k == 6));
  }
  return 0;
}
