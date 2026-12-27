#include "ziran_physics.h"
#include <stdlib.h>
#include <string.h>

/* Two packed coordinates per lane pair. Each iteration consumes exactly one point. */
void zp_transform(ZpPose pose, const ZpVec *src, ZpVec *dst, size_t count) {
  if (count == 1) {
    *dst = zp_world(pose, *src);
    return;
  }
  const double c = cos(pose.angle), s = sin(pose.angle);
#if defined(__x86_64__) && defined(__SSE2__) && !defined(ZP_PORTABLE)
  typedef double Pair __attribute__((vector_size(16)));
  Pair cosine = {c, c}, sine = {-s, s}, origin = {pose.p.x, pose.p.y};
  for (size_t i = 0; i < count; i++) {
    Pair xy, swapped;
    __asm__("movupd %2, %0\n\t"
            "movapd %0, %1\n\t"
            "shufpd $1, %1, %1\n\t"
            "mulpd %3, %0\n\t"
            "mulpd %4, %1\n\t"
            "addpd %1, %0\n\t"
            "addpd %5, %0"
            : "=&x"(xy), "=&x"(swapped)
            : "m"(src[i]), "x"(cosine), "x"(sine), "x"(origin));
    memcpy(dst + i, &xy, sizeof xy);
  }
#else
  for (size_t i = 0; i < count; i++) {
    double x = src[i].x, y = src[i].y;
    dst[i] = (ZpVec){(x * c - y * s) + pose.p.x, (y * c + x * s) + pose.p.y};
  }
#endif
}

static int compare_points(const void *left, const void *right) {
  const ZpVec *a = left, *b = right;
  if (a->x != b->x) {
    return a->x > b->x ? 1 : -1;
  }
  return (a->y > b->y) - (a->y < b->y);
}

/* Build the two monotone halves of the convex hull, dropping collinear points. */
size_t zp_hull(ZpVec *vertices, size_t count) {
  if (count < 3 || count > 8) {
    return 0;
  }
  ZpVec hull[16];
  qsort(vertices, count, sizeof(ZpVec), compare_points);
  size_t used = 0;
  for (int pass = 0; pass < 2; pass++) {
    size_t base = used;
    for (size_t j = 0; j < count; j++) {
      ZpVec p = vertices[pass ? count - 1 - j : j];
      while (used >= base + 2 && zp_cross(zp_sub(hull[used - 1], hull[used - 2]),
                                          zp_sub(p, hull[used - 1])) <= 0) {
        used--;
      }
      hull[used++] = p;
    }
    used--;
  }
  memcpy(vertices, hull, used * sizeof(ZpVec));
  return used;
}

int zp_contains(const ZpShape *s, ZpPose pose, ZpVec world) {
  if (!zp_valid_part(s, 0)) {
    return 0;
  }
  ZpVec p = zp_local(pose, world);
  if (s->kind == ZP_CIRCLE) {
    ZpVec v = zp_sub(p, s->points[0]);
    return zp_dot(v, v) <= s->radius * s->radius;
  }
  if (s->kind != ZP_POLYGON) {
    return 0;
  }
  for (size_t i = 0; i < s->count; i++) {
    ZpVec a = s->points[i], b = s->points[(i + 1) % s->count];
    if (zp_cross(zp_sub(b, a), zp_sub(p, a)) < 0) {
      return 0;
    }
  }
  return 1;
}

ZpBounds zp_bounds(const ZpShape *s, ZpPose pose, size_t child) {
  if (!zp_valid_part(s, child)) {
    return (ZpBounds){0};
  }
  if (s->kind == ZP_CIRCLE) {
    ZpVec p = zp_world(pose, s->points[0]);
    ZpVec r = {s->radius, s->radius};
    return (ZpBounds){zp_sub(p, r), zp_add(p, r)};
  }
  size_t count = s->kind == ZP_CHAIN ? 2 : s->count;
  ZpVec points[8];
  zp_transform(pose, s->points + child, points, count);
  ZpBounds box = {points[0], points[0]};
  for (size_t i = 1; i < count; i++) {
    ZpVec v = points[i];
    if (v.x < box.low.x) {
      box.low.x = v.x;
    }
    if (v.y < box.low.y) {
      box.low.y = v.y;
    }
    if (v.x > box.high.x) {
      box.high.x = v.x;
    }
    if (v.y > box.high.y) {
      box.high.y = v.y;
    }
  }
  double margin = s->kind == ZP_CHAIN ? 0 : s->radius;
  ZpVec d = {margin, margin};
  box.low = zp_sub(box.low, d);
  box.high = zp_add(box.high, d);
  return box;
}

ZpMass zp_mass(const ZpShape *s, double density) {
  if (!zp_valid_part(s, 0)) {
    return (ZpMass){0};
  }
  double weight = 0, inertia = 0;
  ZpVec center = {0, 0};
  if (s->kind == ZP_CIRCLE) {
    center = s->points[0];
    weight = 3.141592653589793 * density * s->radius * s->radius;
    inertia = weight * (zp_dot(center, center) + s->radius * s->radius / 2);
  } else if (s->kind == ZP_EDGE) {
    center = (ZpVec){(s->points[0].x + s->points[1].x) / 2,
                     (s->points[0].y + s->points[1].y) / 2};
  } else if (s->kind == ZP_POLYGON) {
    /* Signed triangle integrals about the local origin. */
    double area = 0;
    for (size_t i = 0; i < s->count; i++) {
      ZpVec a = s->points[i], b = s->points[(i + 1) % s->count];
      double twice = zp_cross(a, b);
      area += twice / 2;
      center.x += twice * (a.x + b.x) / 6;
      center.y += twice * (a.y + b.y) / 6;
      inertia += density * twice * (zp_dot(a, a) + zp_dot(a, b) + zp_dot(b, b)) / 12;
    }
    center.x /= area;
    center.y /= area;
    weight = density * area;
  }
  return (ZpMass){center, weight, inertia};
}

int zp_ray(const ZpShape *s, ZpPose pose, size_t child, ZpVec from, ZpVec to,
           double *limit, ZpVec *direction) {
  if (!zp_valid_part(s, child)) {
    return 0;
  }
  ZpVec start = zp_local(pose, from), delta = zp_sub(zp_local(pose, to), start);
  ZpVec normal = {0, 0};
  double fraction = *limit;
  if (s->kind == ZP_CIRCLE) {
    ZpVec v = zp_sub(start, s->points[0]);
    double a = zp_dot(delta, delta), b = zp_dot(v, delta),
           c = zp_dot(v, v) - s->radius * s->radius;
    double discriminant = b * b - a * c;
    if (a == 0 || discriminant < 0) {
      return 0;
    }
    fraction = (-b - sqrt(discriminant)) / a;
    if (fraction < 0 || fraction > *limit) {
      return 0;
    }
    normal = (ZpVec){(v.x + fraction * delta.x) / s->radius,
                     (v.y + fraction * delta.y) / s->radius};
  } else {
    size_t end = s->kind == ZP_POLYGON ? s->count : child + 1;
    int hit = 0;
    for (size_t i = child; i < end; i++) {
      ZpVec a = s->points[i], side = zp_sub(s->points[(i + 1) % s->count], a);
      double det = zp_cross(delta, side);
      if (!det || (s->kind == ZP_POLYGON && det > 0)) {
        continue;
      }
      double t = zp_cross(zp_sub(a, start), side) / det,
             u = zp_cross(zp_sub(a, start), delta) / det;
      if (t < 0 || t > fraction || u < 0 || u > 1) {
        continue;
      }
      double length = copysign(hypot(side.x, side.y), -det);
      normal = (ZpVec){side.y / length, -side.x / length};
      fraction = t;
      hit = 1;
    }
    if (!hit) {
      return 0;
    }
  }
  *direction = zp_rotate(normal, pose.angle);
  *limit = fraction;
  return 1;
}
