#include "../ziran_physics.h"
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

static void visit(void *context, const ZpProxy *a, const ZpProxy *b) {
  uint64_t *seen = context;
  assert(a->body < b->body);
  uint64_t pair = UINT64_C(1) << (8 * a->body + b->body);
  assert(!(*seen & pair));
  *seen |= pair;
}

static void circles(void) {
  ZpShape *a = calloc(1, sizeof *a + sizeof(ZpVec));
  ZpShape *b = calloc(1, sizeof *b + sizeof(ZpVec));
  assert(a && b);
  a->kind = b->kind = ZP_CIRCLE;
  a->count = b->count = 1;
  a->radius = 2;
  b->radius = 1;
  ZpPose origin = {0}, other = {.p = {3, 0}};
  ZpHit hit;
  assert(zp_intersect(a, origin, 0, b, other, 0, &hit));
  assert(hit.depth == 0 && hit.normal.x == 1 && hit.point.x == 2);
  assert(hit.normal_impulse == 0 && hit.tangent_impulse == 0);
  other.p.x = 4;
  assert(!zp_intersect(a, origin, 0, b, other, 0, &hit));
  assert(zp_intersect(a, origin, 0, b, origin, 0, &hit));
  assert(hit.depth == 3 && hit.normal.x == 1 && hit.point.x == .5);
  other.p = (ZpVec){0, 1};
  b->points[0] = (ZpVec){1, 0};
  other.angle = acos(-1) / 2;
  assert(zp_intersect(a, origin, 0, b, other, 0, &hit));
  assert(fabs(hit.point.y - 1.5) < 1e-12 && fabs(hit.normal.y - 1) < 1e-12);
  assert(!zp_intersect(a, origin, 1, b, other, 0, &hit));
  free(a);
  free(b);
}

int main(void) {
  circles();
  ZpProxy proxies[8];
  for (size_t i = 0; i < 8; i++) {
    double x = i / 2, y = i == 5 ? 4 : 0;
    proxies[i] = (ZpProxy){.bounds = {{x, y}, {x + 1, y + 1}}, .body = i};
  }
  for (size_t n = 0; n <= 8; n++) {
    uint64_t expected = 0, seen = 0;
    for (size_t i = 0; i < n; i++) {
      for (size_t j = i + 1; j < n; j++) {
        if (zp_overlap(proxies[i].bounds, proxies[j].bounds)) {
          expected |= UINT64_C(1) << (8 * i + j);
        }
      }
    }
    zp_sweep(proxies, n, visit, &seen);
    assert(seen == expected);
  }
  for (size_t i = 0; i < 8; i++) {
    proxies[i].bounds.low.x = proxies[i].bounds.high.x = 7 - i;
  }
  proxies[0].bounds.low.x = 0;
  uint64_t seen = 0;
  zp_sweep(proxies, 8, visit, &seen);
  assert(seen == UINT64_C(0xde));
  puts("PASS circle contacts and ordered, tied, touching and reversed sweep bounds");
  return 0;
}
