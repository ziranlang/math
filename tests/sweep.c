#include "../ziran_physics.h"
#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void visit(void *context, const ZpProxy *a, const ZpProxy *b) {
  uint64_t *seen = context;
  assert(a->body < b->body);
  uint64_t pair = UINT64_C(1) << (8 * a->body + b->body);
  assert(!(*seen & pair));
  *seen |= pair;
}

typedef struct {
  size_t pairs[64][2], count;
} Visits;

static void record(void *context, const ZpProxy *a, const ZpProxy *b) {
  Visits *visits = context;
  assert(a->body < b->body && visits->count < 64);
  visits->pairs[visits->count][0] = a->child;
  visits->pairs[visits->count++][1] = b->child;
}

/* Compare the exact visit sequence with exhaustive overlap checks in the
 * sweep's x order, including repeated bodies and varying vertical extents. */
static void columns(void) {
  for (int direction = -1; direction <= 1; direction++) {
    for (int gap = 0; gap < 8; gap++) {
      for (int displaced = -1; displaced < 8; displaced++) {
        ZpProxy proxies[8];
        for (int i = 0; i < 8; i++) {
          double y = direction * gap * (i == displaced ? 0 : i);
          double low = y - (direction <= 0 ? i % 3 : 0);
          double high = y + (direction >= 0 ? i % 4 : 0);
          proxies[i] = (ZpProxy){.bounds = {{0, low}, {1, high}},
                                 .body = (size_t)(7 - i) % 5,
                                 .child = (size_t)i};
        }
        Visits visits = {0};
        zp_sweep(proxies, 8, record, &visits);
        size_t next = 0;
        for (size_t i = 0; i < 8; ++i) {
          for (size_t j = i + 1; j < 8; ++j) {
            const ZpProxy *a = proxies + i, *b = proxies + j;
            if (a->body == b->body || !zp_overlap(a->bounds, b->bounds)) {
              continue;
            }
            assert(next < visits.count);
            assert(visits.pairs[next][0] == (a->body < b->body ? i : j));
            assert(visits.pairs[next][1] == (a->body < b->body ? j : i));
            next++;
          }
        }
        assert(next == visits.count);
      }
    }
  }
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
  ZpBounds bounds = zp_bounds(b, other, 0);
  assert(fabs(bounds.low.x + 1) < 1e-12 && fabs(bounds.high.x - 1) < 1e-12);
  assert(bounds.low.y == 1 && bounds.high.y == 3);
  other = (ZpPose){.p = {-4, 5}, .angle = -0.0};
  b->points[0] = (ZpVec){1, -2};
  bounds = zp_bounds(b, other, 0);
  assert(bounds.low.x == -4 && bounds.high.x == -2);
  assert(bounds.low.y == 2 && bounds.high.y == 4);
  assert(!zp_intersect(a, origin, 1, b, other, 0, &hit));
  free(a);
  free(b);
}

static void translations(void) {
  ZpVec zero = {0}, end;
  for (int motion = ZP_STATIC; motion <= ZP_DYNAMIC; motion++) {
    for (int i = -12; i <= 12; i++) {
      ZpBody b = zp_body(motion, (ZpVec){-0.0, i / 7.0});
      b.velocity = (ZpVec){i / 3.0, (-i) / 5.0};
      ZpBody ref = b;
      for (size_t n = 0; n <= 256; n++) {
        assert(zp_translation(&b, zero, 1.0 / 60, 0, n, &end));
        assert(!memcmp(&ref.pose.p, &end, sizeof end));
        zp_integrate(&ref, zero, 1.0 / 60, 0);
      }
    }
  }
  ZpBody b = zp_body(ZP_DYNAMIC, zero);
  end = (ZpVec){37, 18};
  assert(!zp_translation(&b, zero, .1, 1, 8, &end));
  assert(!zp_translation(&b, (ZpVec){0, 10}, .1, 0, 8, &end));
  b.velocity.y = -0.0;
  assert(!zp_translation(&b, zero, .1, 0, 8, &end));
  b.velocity.y = 0;
  b.omega = 1;
  assert(!zp_translation(&b, zero, .1, 0, 8, &end));
  b.omega = 0;
  b.bullet = 1;
  assert(!zp_translation(&b, zero, .1, 0, 8, &end));
  assert(end.x == 37 && end.y == 18);
}

int main(void) {
  translations();
  circles();
  columns();
  for (int sign = 0; sign < 2; sign++) {
    ZpPose pose = {.p = {-0.0, -0.0}, .angle = sign ? -0.0 : 0.0};
    ZpVec point = {-0.0, -0.0};
    ZpVec expected = zp_add(pose.p, zp_rotate(point, pose.angle));
    zp_transform(pose, &point, &point, 1);
    assert(signbit(point.x) == signbit(expected.x));
    assert(signbit(point.y) == signbit(expected.y));
  }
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
