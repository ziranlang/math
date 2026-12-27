#include "../ziran_rotation3.h"
#include <assert.h>

int main(void) {
  const double pi = acos(-1.0);
  double q[4], r[4];
  zx_quat_axis_angle(q, zx_vec3(0, 1, 0), pi / 2);
  ZxMathVec3 v = zx_vec3_rotate(zx_vec3(0, 2, 3), q);
  assert(fabs(v.x - 3) < 1e-14 && v.y == 2 && fabs(v.z) < 1e-14);
  zx_quat_product(q, q, q);
  assert(fabs(q[1] - 1) < 1e-14 && fabs(q[3]) < 1e-14);
  double identity[9] = {1, 0, 0, 0, 1, 0, 0, 0, 1};
  zx_rotation_axis_angle(r, identity, 1e-10, 1e-9);
  assert(r[0] == 1 && r[1] == 0 && r[2] == 0 && r[3] == 0);
  double quarter[9] = {0, -1, 0, 1, 0, 0, 0, 0, 1};
  zx_rotation_axis_angle(r, quarter, 1e-10, 1e-9);
  assert(r[0] == 0 && r[1] == 0 && r[2] == -1 && r[3] == pi / 2);
  double half[9] = {0, -1, 0, -1, 0, 0, 0, 0, -1};
  zx_rotation_axis_angle(r, half, 1e-10, 1e-9);
  assert(fabs(r[0] + sqrt(0.5)) < 1e-14 && fabs(r[1] - sqrt(0.5)) < 1e-14 &&
         r[2] == 0 && r[3] == pi);
  v = zx_vec3_project(zx_vec3(3, 1, 4), zx_vec3(2, 2, 0));
  assert(v.x == 2 && v.y == 2 && v.z == 0);
  v = zx_vec3_project(v, zx_vec3(0, 0, 0));
  assert(zx_vec3_length(v) == 0);
  v = zx_vec3_spherical(4, pi / 2, -pi / 2);
  assert(v.x == -4 && fabs(v.y) < 1e-14 && fabs(v.z) < 1e-14);
  return 0;
}
