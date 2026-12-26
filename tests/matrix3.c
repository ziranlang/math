#include "../ziran_matrix3.h"
#include <assert.h>
#include <math.h>

static void check_identity(ZxMat3f m) {
  for (int i = 0; i < 9; ++i) {
    assert(fabs(m.v[i] - (i % 4 == 0)) < 0.00001);
  }
}

int main(void) {
  ZxAffine2f t = {1, 0, 5, 0, 1, -6}, scale = {2, 0, 0, 0, -4, 0};
  ZxAffine2f a = zx_affine2f_product(t, scale), b = zx_affine2f_product(scale, t);
  assert(a.x == 5 && a.y == -6 && b.x == 10 && b.y == 24);
  assert(zx_affine2f_det(a) == -8);
  ZxAffine2f inv = a;
  assert(zx_affine2f_inverse(inv, &inv));
  check_identity(zx_mat3f_from_affine(zx_affine2f_product(a, inv)));
  assert(!zx_affine2f_inverse((ZxAffine2f){1, 2, 3, 2, 4, 6}, &a));
  assert(a.a == 2 && a.d == -4 && a.x == 5 && a.y == -6);
  ZxMat3f m = {{1, 4, 2, 3, -1, 7, -2, 0, 5}}, n = m;
  assert(zx_mat3f_det(m) == -125);
  assert(zx_mat3f_inverse(n, &n));
  check_identity(zx_mat3f_product(m, n));
  check_identity(zx_mat3f_product(n, m));
  assert(!zx_mat3f_inverse((ZxMat3f){{0}}, &n));
  check_identity(zx_mat3f_product(m, n));
  ZxMat3f r = zx_mat3f_rotation(0, 0, 1, 0, 1);
  assert(zx_mat3f_component(r, 0, 1, 2, 3) == -2);
  assert(zx_mat3f_component(r, 1, 1, 2, 3) == 1);
  assert(zx_mat3f_component(r, 2, 1, 2, 3) == 3);
  check_identity(zx_mat3f_product(r, zx_mat3f_transpose(r)));
  assert(zx_mat3f_to_affine(m).x == -2);
  return 0;
}
