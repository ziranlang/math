#include "ziran_physics.h"
#include <float.h>
#include <stdlib.h>
#include <string.h>

static int compare_proxy(const void *left, const void *right) {
  const ZpProxy *a = left, *b = right;
  double x = a->bounds.low.x, y = b->bounds.low.x;
  return (x > y) - (x < y);
}

void zp_sweep(ZpProxy *proxies, size_t count, ZpVisit visit, void *context) {
  if (count < 2) {
    return;
  }
  /* Ordered bodies often remain ordered across steps. The sweep needs
   * only nondecreasing lower bounds, including ties at the same x. */
  for (size_t i = 1; i < count; i++) {
    if (!(proxies[i - 1].bounds.low.x <= proxies[i].bounds.low.x)) {
      qsort(proxies, count, sizeof(*proxies), compare_proxy);
      break;
    }
  }
  /* Columns and sloped rows can overlap along x for their entire length.
   * Keep the original visit order, but stop at a vertical gap when the
   * remaining near edges can only move farther away. */
  int rising = 1, falling = 1;
  for (size_t i = 1; i < count && (rising || falling); ++i) {
    rising &= proxies[i - 1].bounds.low.y <= proxies[i].bounds.low.y;
    falling &= proxies[i - 1].bounds.high.y >= proxies[i].bounds.high.y;
  }
  for (size_t i = 0; i < count; i++) {
    const ZpProxy *a = proxies + i;
    for (size_t j = i + 1; j < count; j++) {
      const ZpProxy *b = proxies + j;
      if (b->bounds.low.x > a->bounds.high.x) {
        break;
      }
      if (a->bounds.high.y < b->bounds.low.y) {
        if (rising) {
          break;
        }
        continue;
      }
      if (a->bounds.low.y > b->bounds.high.y) {
        if (falling) {
          break;
        }
        continue;
      }
      if (a->body == b->body) {
        continue;
      }
      if (a->body < b->body) {
        visit(context, a, b);
      } else {
        visit(context, b, a);
      }
    }
  }
}

/* Convex parts never exceed eight vertices. Chains expose one edge per child. */
typedef struct {
  ZpVec v[8];
  size_t count;
  double radius;
} Part;

static Part part(const ZpShape *s, ZpPose pose, size_t child) {
  Part p = {.count = s->kind == ZP_CHAIN ? 2 : s->count, .radius = s->radius};
  zp_transform(pose, s->points + child, p.v, p.count);
  return p;
}

static ZpVec support(const Part *p, ZpVec axis) {
  ZpVec point = p->v[0];
  double best = zp_dot(point, axis);
  int count = 1;
  for (size_t i = 1; i < p->count; i++) {
    double d = zp_dot(p->v[i], axis);
    if (d > best + 1e-10) {
      point = p->v[i];
      best = d;
      count = 1;
    } else if (fabs(d - best) < 1e-10) {
      point = zp_add(point, p->v[i]);
      count++;
    }
  }
  return zp_add(zp_mul(point, 1.0 / count), zp_mul(axis, p->radius));
}

static int test_axis(const Part *a, const Part *b, ZpVec axis, ZpHit *hit) {
  ZpVec n = zp_unit(axis);
  double lo = DBL_MAX, hi = -DBL_MAX, low = DBL_MAX, high = -DBL_MAX;
  for (size_t i = 0; i < a->count; i++) {
    double d = zp_dot(a->v[i], n);
    if (d < lo) {
      lo = d;
    }
    if (d > hi) {
      hi = d;
    }
  }
  for (size_t i = 0; i < b->count; i++) {
    double d = zp_dot(b->v[i], n);
    if (d < low) {
      low = d;
    }
    if (d > high) {
      high = d;
    }
  }
  double forward = hi - low, reverse = high - lo,
         depth = fmin(forward, reverse) + a->radius + b->radius;
  if (depth < 0) {
    return 0;
  }
  if (depth < hit->depth) {
    hit->depth = depth;
    hit->normal = forward < reverse ? n : zp_mul(n, -1);
  }
  return 1;
}

/* A minimum between disjoint convex parts occurs at a vertex projected
 * onto an opposing edge. Keep squared distances until the winning pair. */
double zp_distance(const ZpShape *sa, ZpPose pa, const ZpShape *sb, ZpPose pb, ZpVec *x,
                   ZpVec *y) {
  double best = DBL_MAX;
  ZpHit hit;
  for (size_t i = 0; zp_valid_part(sa, i); i++) {
    Part a = part(sa, pa, i);
    for (size_t j = 0; zp_valid_part(sb, j); j++) {
      if (zp_intersect(sa, pa, i, sb, pb, j, &hit)) {
        *x = *y = hit.point;
        return 0;
      }
      Part b = part(sb, pb, j);
      for (int reverse = 0; reverse < 2; reverse++) {
        const Part *p = reverse ? &b : &a, *q = reverse ? &a : &b;
        for (size_t v = 0; v < p->count; v++) {
          for (size_t e = 0; e < q->count; e++) {
            ZpVec start = q->v[e], edge = zp_sub(q->v[(e + 1) % q->count], start);
            double square = zp_dot(edge, edge);
            double t = square ? zp_dot(zp_sub(p->v[v], start), edge) / square : 0;
            ZpVec point = zp_add(start, zp_mul(edge, t < 0   ? 0
                                                     : t > 1 ? 1
                                                             : t)),
                  delta = zp_sub(p->v[v], point);
            double d = zp_dot(delta, delta);
            if (d < best) {
              best = d;
              *x = reverse ? point : p->v[v];
              *y = reverse ? p->v[v] : point;
            }
          }
        }
      }
    }
  }
  if (best == DBL_MAX) {
    return -1;
  }
  double length = sqrt(best);
  if (length <= sa->radius + sb->radius) {
    *x = *y = zp_mul(zp_add(*x, *y), .5);
    return 0;
  }
  ZpVec unit = zp_mul(zp_sub(*y, *x), 1 / length);
  *x = zp_add(*x, zp_mul(unit, sa->radius));
  *y = zp_sub(*y, zp_mul(unit, sb->radius));
  return length - sa->radius - sb->radius;
}

int zp_intersect(const ZpShape *sa, ZpPose pa, size_t ia, const ZpShape *sb, ZpPose pb,
                 size_t ib, ZpHit *hit) {
  if (!zp_valid_part(sa, ia) || !zp_valid_part(sb, ib) || !hit) {
    return 0;
  }
  *hit = (ZpHit){.depth = DBL_MAX};
  /* A circle has a single support point before adding its radius. Avoid
   * constructing two polygon workspaces and scanning their vertices. */
  if (sa->kind == ZP_CIRCLE && sb->kind == ZP_CIRCLE) {
    ZpVec a = zp_world(pa, sa->points[0]), b = zp_world(pb, sb->points[0]);
    ZpVec d = zp_sub(b, a);
    double distance = zp_length(d);
    hit->depth = sa->radius + sb->radius - distance;
    if (hit->depth < 0) {
      return 0;
    }
    hit->normal = distance > 0 ? zp_mul(d, 1 / distance) : (ZpVec){1, 0};
    ZpVec edge = zp_add(a, zp_mul(hit->normal, sa->radius));
    hit->point = zp_sub(edge, zp_mul(hit->normal, hit->depth / 2));
    return 1;
  }
  Part a = part(sa, pa, ia), b = part(sb, pb, ib);
  for (int side = 0; side < 2; side++) {
    const Part *p = side ? &b : &a, *other = side ? &a : &b;
    if (p->count == 1) {
      continue;
    }
    for (size_t i = 0; i < p->count; i++) {
      ZpVec edge = zp_sub(p->v[(i + 1) % p->count], p->v[i]);
      if (!test_axis(&a, &b, zp_perp(edge), hit)) {
        return 0;
      }
      if (p->count == 2 && !test_axis(&a, &b, edge, hit)) {
        return 0;
      }
      if (other->count == 1 && !test_axis(&a, &b, zp_sub(p->v[i], other->v[0]), hit)) {
        return 0;
      }
    }
  }
  ZpVec x = support(&a, hit->normal), y = support(&b, zp_mul(hit->normal, -1));
  hit->point = a.count == 1   ? zp_sub(x, zp_mul(hit->normal, hit->depth / 2))
               : b.count == 1 ? zp_add(y, zp_mul(hit->normal, hit->depth / 2))
                              : zp_mul(zp_add(x, y), .5);
  return 1;
}

ZpBody zp_body(ZpMotion kind, ZpVec p) {
  return (ZpBody){.pose.p = p,
                  .mass.mass = kind == ZP_DYNAMIC ? 1 : 0,
                  .motion = kind,
                  .active = 1,
                  .awake = 1,
                  .gravity_scale = 1,
                  .sleeping_allowed = 1};
}

static double inverse_mass(const ZpBody *b) {
  return b->motion == ZP_DYNAMIC && b->mass.mass > 0 ? 1 / b->mass.mass : 0;
}

static double inverse_inertia(const ZpBody *b) {
  double i = b->mass.inertia - b->mass.mass * zp_dot(b->mass.center, b->mass.center);
  return !b->fixed && b->motion == ZP_DYNAMIC && i > 1e-14 ? 1 / i : 0;
}

static ZpVec arm(const ZpBody *b, ZpVec p) {
  return zp_sub(p, zp_world(b->pose, b->mass.center));
}

ZpVec zp_velocity(const ZpBody *b, ZpVec p) {
  return zp_add(b->velocity, zp_mul(zp_perp(arm(b, p)), b->omega));
}

void zp_apply(ZpBody *b, ZpVec v, ZpVec p, double torque, int impulse, int wake) {
  if (b->motion != ZP_DYNAMIC) {
    return;
  }
  if (wake) {
    b->awake = 1;
    b->idle = 0;
  }
  if (!b->awake) {
    return;
  }
  torque += zp_cross(arm(b, p), v);
  if (impulse) {
    b->velocity = zp_add(b->velocity, zp_mul(v, inverse_mass(b)));
    b->omega += torque * inverse_inertia(b);
  } else {
    b->force = zp_add(b->force, v);
    b->torque += torque;
  }
}

void zp_integrate(ZpBody *b, ZpVec gravity, double dt, int sleeping) {
  if (!b->active || !b->awake || b->motion == ZP_STATIC) {
    return;
  }
  if (b->motion == ZP_DYNAMIC) {
    ZpVec acc =
        zp_add(zp_mul(gravity, b->gravity_scale), zp_mul(b->force, inverse_mass(b)));
    b->velocity =
        zp_mul(zp_add(b->velocity, zp_mul(acc, dt)), 1 / (1 + dt * b->damping));
    b->omega = (b->omega + dt * b->torque * inverse_inertia(b)) /
               (1 + dt * b->angular_damping);
    if (sleeping && b->sleeping_allowed && zp_dot(b->velocity, b->velocity) < 1e-4 &&
        fabs(b->omega) < 0.035) {
      b->idle += dt;
      if (b->idle > .5) {
        b->awake = 0;
        b->velocity = (ZpVec){0};
        b->omega = 0;
      }
    } else {
      b->idle = 0;
    }
  }
  ZpVec shift = zp_mul(b->velocity, dt);
  if (!b->fixed && b->omega != 0) {
    ZpVec center = zp_rotate(b->mass.center, b->pose.angle);
    b->pose.angle += dt * b->omega;
    shift = zp_add(shift, zp_sub(center, zp_rotate(b->mass.center, b->pose.angle)));
  }
  b->pose.p = zp_add(b->pose.p, shift);
}

/* A fixed point of the velocity, rotation and sleep update stays fixed:
 * none of those calculations depend on world position. Keep the individual
 * additions, since multiplying the displacement by count rounds differently. */
int zp_translation(const ZpBody *body, ZpVec gravity, double dt, int sleeping,
                   size_t count, ZpVec *end) {
  ZpVec p = body->pose.p;
  if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(body->pose.angle) ||
      !isfinite(dt) || dt < 0 || body->bullet) {
    return 0;
  }
  if (count && body->active && body->awake && body->motion != ZP_STATIC) {
    ZpBody next;
    memcpy(&next, body, sizeof next);
    zp_integrate(&next, gravity, dt, sleeping);
    p = next.pose.p;
    next.pose.p = body->pose.p;
    if ((!next.fixed && next.omega != 0) || memcmp(&next, body, sizeof next)) {
      return 0;
    }
    ZpVec shift = zp_mul(next.velocity, dt);
    for (size_t i = 1; i < count; i++) {
      p = zp_add(p, shift);
    }
    if (!isfinite(p.x) || !isfinite(p.y)) {
      return 0;
    }
  }
  *end = p;
  return 1;
}

static double effective(const ZpBody *a, const ZpBody *b, ZpVec p, ZpVec n) {
  double x = zp_cross(arm(a, p), n), y = zp_cross(arm(b, p), n);
  return inverse_mass(a) + inverse_mass(b) + x * x * inverse_inertia(a) +
         y * y * inverse_inertia(b);
}

void zp_collide(ZpBody *a, ZpBody *b, ZpHit *hit, double restitution, double friction) {
  double ma = inverse_mass(a), mb = inverse_mass(b);
  if (ma + mb == 0) {
    return;
  }
  ZpVec n = hit->normal, p = hit->point, t = zp_perp(n),
        delta = zp_sub(zp_velocity(b, p), zp_velocity(a, p));
  double j = fmax(0, -(1 + restitution) * zp_dot(delta, n) / effective(a, b, p, n));
  double f = fmax(-friction * j,
                  fmin(friction * j, -zp_dot(delta, t) / effective(a, b, p, t)));
  hit->normal_impulse = j;
  hit->tangent_impulse = f;
  ZpVec impulse = zp_add(zp_mul(n, j), zp_mul(t, f));
  if (j > 0) {
    zp_apply(a, zp_mul(impulse, -1), p, 0, 1, 1);
    zp_apply(b, impulse, p, 0, 1, 1);
  }
  ZpVec correction = zp_mul(n, 0.8 * fmax(0, hit->depth - .001) / (ma + mb));
  a->pose.p = zp_sub(a->pose.p, zp_mul(correction, ma));
  b->pose.p = zp_add(b->pose.p, zp_mul(correction, mb));
}
