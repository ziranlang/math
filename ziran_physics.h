#ifndef ZIRAN_PHYSICS_H
#define ZIRAN_PHYSICS_H
#include "ziran_math.h"
#include <math.h>

/* Distance in metres, angle in radians, time in seconds. No runtime or window
 * dependency. */
typedef ZxMathPoint ZpVec;

typedef struct {
  ZpVec low, high;
} ZpBounds;

typedef enum { ZP_CIRCLE, ZP_POLYGON, ZP_EDGE, ZP_CHAIN } ZpKind;

typedef struct {
  ZpKind kind;
  size_t count;
  double radius;
  ZpVec previous, next;
  int has_previous, has_next;
  ZpVec points[];
} ZpShape;

typedef struct {
  ZpVec p;
  double angle;
} ZpPose;

typedef struct {
  ZpVec center;
  double mass, inertia;
} ZpMass;

typedef struct {
  ZpVec normal, point;
  double depth, normal_impulse, tangent_impulse;
} ZpHit;

static inline ZpVec zp_add(ZpVec a, ZpVec b) {
  return (ZpVec){a.x + b.x, a.y + b.y};
}

static inline ZpVec zp_sub(ZpVec a, ZpVec b) {
  return (ZpVec){a.x - b.x, a.y - b.y};
}

static inline ZpVec zp_mul(ZpVec a, double k) {
  return (ZpVec){a.x * k, a.y * k};
}

static inline double zp_dot(ZpVec a, ZpVec b) {
  return a.x * b.x + a.y * b.y;
}

static inline double zp_cross(ZpVec a, ZpVec b) {
  return a.x * b.y - a.y * b.x;
}

static inline double zp_length(ZpVec a) {
  return sqrt(zp_dot(a, a));
}

static inline ZpVec zp_unit(ZpVec a) {
  double len = zp_length(a);
  return len > 0 ? zp_mul(a, 1 / len) : (ZpVec){1, 0};
}

static inline ZpVec zp_perp(ZpVec v) {
  return (ZpVec){-v.y, v.x};
}

static inline ZpVec zp_rotate(ZpVec p, double a) {
  double c = cos(a), s = sin(a);
  return (ZpVec){p.x * c - p.y * s, p.x * s + p.y * c};
}

static inline ZpVec zp_world(ZpPose t, ZpVec v) {
  return zp_add(t.p, zp_rotate(v, t.angle));
}

static inline ZpVec zp_local(ZpPose t, ZpVec v) {
  return zp_rotate(zp_sub(v, t.p), -t.angle);
}

static inline int zp_overlap(ZpBounds a, ZpBounds b) {
  return a.low.x <= b.high.x && a.high.x >= b.low.x && a.low.y <= b.high.y &&
         a.high.y >= b.low.y;
}

static inline int zp_valid_part(const ZpShape *s, size_t child) {
  if (!s || !s->count) {
    return 0;
  }
  if (s->kind == ZP_CHAIN) {
    return child < s->count - 1;
  }
  if (child) {
    return 0;
  }
  if (s->kind == ZP_CIRCLE) {
    return s->count == 1;
  }
  if (s->kind == ZP_EDGE) {
    return s->count == 2;
  }
  return s->kind == ZP_POLYGON && s->count >= 3 && s->count <= 8;
}

/* Reuse caller-owned proxies across steps. The visitor sees each overlapping
 * pair once, ordered by its original body indices. */
typedef struct {
  ZpBounds bounds;
  size_t body, child;
  void *data;
} ZpProxy;

typedef void (*ZpVisit)(void *context, const ZpProxy *a, const ZpProxy *b);
void zp_sweep(ZpProxy *proxies, size_t count, ZpVisit visit, void *context);

/* In-place transformation is permitted. Hull input holds 3 to 8 vertices. */
void zp_transform(ZpPose pose, const ZpVec *src, ZpVec *dst, size_t count);
size_t zp_hull(ZpVec *points, size_t count);
ZpMass zp_mass(const ZpShape *shape, double density);
ZpBounds zp_bounds(const ZpShape *shape, ZpPose pose, size_t child);
int zp_contains(const ZpShape *shape, ZpPose pose, ZpVec p);
int zp_ray(const ZpShape *shape, ZpPose pose, size_t child, ZpVec from, ZpVec to,
           double *fraction, ZpVec *normal);
double zp_distance(const ZpShape *, ZpPose, const ZpShape *, ZpPose, ZpVec *, ZpVec *);
int zp_intersect(const ZpShape *a, ZpPose pa, size_t ia, const ZpShape *b, ZpPose pb,
                 size_t ib, ZpHit *hit);

typedef enum { ZP_STATIC, ZP_KINEMATIC, ZP_DYNAMIC } ZpMotion;

typedef struct {
  ZpPose pose;
  ZpMass mass;
  ZpVec velocity, force;
  double omega, torque, damping, angular_damping, gravity_scale, idle;
  ZpMotion motion;
  int active, awake, bullet, fixed, sleeping_allowed;
} ZpBody;

ZpBody zp_body(ZpMotion motion, ZpVec position);
ZpVec zp_velocity(const ZpBody *b, ZpVec point);
void zp_apply(ZpBody *b, ZpVec vector, ZpVec point, double torque, int impulse,
              int wake);
void zp_integrate(ZpBody *b, ZpVec gravity, double dt, int sleeping);
void zp_collide(ZpBody *a, ZpBody *b, ZpHit *hit, double restitution, double friction);

typedef enum {
  ZP_DISTANCE,
  ZP_FRICTION,
  ZP_GEAR,
  ZP_MOTOR,
  ZP_MOUSE,
  ZP_PRISMATIC,
  ZP_PULLEY,
  ZP_REVOLUTE,
  ZP_ROPE,
  ZP_WELD,
  ZP_WHEEL
} ZpJointKind;

typedef struct ZpJoint {
  ZpJointKind kind;
  ZpBody *a, *b;
  struct ZpJoint *driver, *driven;
  ZpVec local_a, local_b, ground_a, ground_b, axis, target, offset, impulse;
  double max_a, max_b;
  double reference, length, ratio, constant, frequency, damping, max_force, max_torque,
      angular_offset, correction;
  double lower, upper, speed, motor_force, motor_torque, motor_impulse, angular_impulse;
  int collide, limited, motor;
} ZpJoint;

ZpJoint zp_joint(ZpJointKind kind, ZpBody *a, ZpBody *b, ZpVec anchor_a,
                 ZpVec anchor_b);
ZpVec zp_anchor_a(const ZpJoint *j);
ZpVec zp_anchor_b(const ZpJoint *j);
double zp_coordinate(const ZpJoint *j);
double zp_joint_speed(const ZpJoint *j);
void zp_solve(ZpJoint *j, double dt);
#endif
