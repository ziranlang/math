#include "ziran_physics.h"
#include <float.h>

ZpJoint zp_joint(ZpJointKind kind, ZpBody *a, ZpBody *b, ZpVec x, ZpVec y) {
  return (ZpJoint){.kind = kind,
                   .a = a,
                   .b = b,
                   .local_a = zp_local(a->pose, x),
                   .local_b = zp_local(b->pose, y),
                   .axis = {1, 0},
                   .reference = b->pose.angle - a->pose.angle,
                   .length = zp_length(zp_sub(y, x)),
                   .ratio = 1,
                   .correction = .3,
                   .offset = zp_local(a->pose, b->pose.p),
                   .angular_offset = b->pose.angle - a->pose.angle};
}

ZpVec zp_anchor_a(const ZpJoint *j) {
  return j->kind == ZP_MOUSE ? j->target : zp_world(j->a->pose, j->local_a);
}

ZpVec zp_anchor_b(const ZpJoint *j) {
  return zp_world(j->b->pose, j->local_b);
}

static ZpVec axis(const ZpJoint *j) {
  return zp_rotate(j->axis, j->a->pose.angle);
}

double zp_coordinate(const ZpJoint *j) {
  if (j->kind == ZP_REVOLUTE) {
    return j->b->pose.angle - j->a->pose.angle - j->reference;
  }
  return zp_dot(zp_sub(zp_anchor_b(j), zp_anchor_a(j)), axis(j));
}

double zp_joint_speed(const ZpJoint *j) {
  if (j->kind == ZP_REVOLUTE || j->kind == ZP_WHEEL) {
    return j->b->omega - j->a->omega;
  }
  ZpVec a = zp_anchor_a(j), b = zp_anchor_b(j);
  return zp_dot(zp_sub(zp_velocity(j->b, b), zp_velocity(j->a, a)), axis(j)) +
         j->a->omega * zp_dot(zp_perp(axis(j)), zp_sub(b, a));
}

static double inv(const ZpBody *b) {
  return b->motion == ZP_DYNAMIC && b->mass.mass > 0 ? 1 / b->mass.mass : 0;
}

static double angular(const ZpBody *b) {
  double inertia =
      b->mass.inertia - b->mass.mass * zp_dot(b->mass.center, b->mass.center);
  return inv(b) && !b->fixed && inertia > 1e-14 ? 1 / inertia : 0;
}

static double clamp(double v, double low, double high) {
  return fmin(high, fmax(low, v));
}

static double spring(double error, double speed, double hz, double damping, double dt) {
  if (hz <= 0) {
    return -error / dt - speed;
  }
  double w = 6.283185307179586 * hz;
  return -dt * (w * w * error + (2 * damping * w + dt * w * w) * speed) /
         (1 + dt * (2 * damping * w + dt * w * w));
}

/* Project one constraint along its Jacobian, using inverse mass weights. */
static void linear(ZpJoint *j, ZpVec delta, double dt, double cap) {
  double a = j->kind == ZP_MOUSE ? 0 : inv(j->a), b = inv(j->b);
  if (a + b <= 0) {
    return;
  }
  ZpVec impulse = zp_mul(delta, 1 / (a + b));
  double length = zp_length(impulse);
  if (length > cap) {
    impulse = zp_mul(impulse, cap / length);
  }
  j->impulse = zp_add(j->impulse, impulse);
  j->a->velocity = zp_sub(j->a->velocity, zp_mul(impulse, a));
  j->b->velocity = zp_add(j->b->velocity, zp_mul(impulse, b));
  j->a->pose.p = zp_sub(j->a->pose.p, zp_mul(impulse, a * dt));
  j->b->pose.p = zp_add(j->b->pose.p, zp_mul(impulse, b * dt));
}

static double twist(ZpJoint *j, double delta, double dt, double cap) {
  double a = angular(j->a), b = angular(j->b);
  if (a + b <= 0) {
    return 0;
  }
  double impulse = clamp(delta / (a + b), -cap, cap);
  j->angular_impulse += impulse;
  j->a->omega -= a * impulse;
  j->b->omega += b * impulse;
  j->a->pose.angle -= dt * a * impulse;
  j->b->pose.angle += dt * b * impulse;
  return impulse;
}

static void drive(ZpJoint *j, double delta, double dt) {
  if (j->kind == ZP_REVOLUTE) {
    twist(j, delta, dt, DBL_MAX);
  } else {
    linear(j, zp_mul(axis(j), delta), dt, DBL_MAX);
  }
}

void zp_solve(ZpJoint *j, double dt) {
  j->impulse = (ZpVec){0};
  j->angular_impulse = j->motor_impulse = 0;
  ZpBody *a = j->a, *b = j->b;
  if (dt <= 0 || !a->active || !b->active) {
    return;
  }
  ZpVec x = zp_anchor_a(j), y = zp_anchor_b(j), d = zp_sub(y, x),
        v = zp_sub(zp_velocity(b, y), zp_velocity(a, x)), n = axis(j);
  double angle = b->pose.angle - a->pose.angle, omega = b->omega - a->omega;
  switch (j->kind) {
  case ZP_DISTANCE:
  case ZP_ROPE: {
    double error = zp_length(d) - j->length;
    if (j->kind == ZP_ROPE && error <= 0) {
      return;
    }
    ZpVec normal = zp_unit(d);
    double change = j->frequency > 0
                        ? spring(error, zp_dot(v, normal), j->frequency, j->damping, dt)
                        : -error / dt;
    linear(j, zp_mul(normal, change), dt, DBL_MAX);
    break;
  }
  case ZP_FRICTION:
    linear(j, zp_mul(v, -1), dt, j->max_force * dt);
    twist(j, -omega, dt, j->max_torque * dt);
    break;
  case ZP_MOUSE: {
    ZpVec u = zp_velocity(b, y);
    linear(j,
           (ZpVec){spring(d.x, u.x, j->frequency, j->damping, dt),
                   spring(d.y, u.y, j->frequency, j->damping, dt)},
           dt, j->max_force * dt);
    break;
  }
  case ZP_MOTOR:
    linear(j,
           zp_mul(zp_sub(zp_world(a->pose, j->offset), b->pose.p), j->correction / dt),
           dt, j->max_force * dt);
    twist(j, (j->angular_offset - angle) * j->correction / dt, dt, j->max_torque * dt);
    break;
  case ZP_GEAR: {
    double error =
        zp_coordinate(j->driver) + j->ratio * zp_coordinate(j->driven) - j->constant;
    double k = -error / (dt * (1 + j->ratio * j->ratio));
    drive(j->driver, k, dt);
    drive(j->driven, k * j->ratio, dt);
    break;
  }
  case ZP_PULLEY: {
    ZpVec u = zp_sub(x, j->ground_a), w = zp_sub(y, j->ground_b);
    double k = inv(a) + j->ratio * j->ratio * inv(b);
    if (!k) {
      return;
    }
    double impulse = (j->constant - zp_length(u) - j->ratio * zp_length(w)) / (dt * k);
    ZpVec left = zp_mul(zp_unit(u), impulse * inv(a));
    j->impulse = zp_mul(zp_unit(w), impulse * j->ratio);
    ZpVec right = zp_mul(j->impulse, inv(b));
    if (inv(a) && j->max_a > 0 && zp_length(u) + impulse * inv(a) * dt > j->max_a) {
      left = zp_mul(zp_unit(u), (j->max_a - zp_length(u)) / dt);
    }
    if (inv(b) && j->max_b > 0 &&
        zp_length(w) + impulse * j->ratio * inv(b) * dt > j->max_b) {
      right = zp_mul(zp_unit(w), (j->max_b - zp_length(w)) / dt);
      j->impulse = zp_mul(right, 1 / inv(b));
    }
    a->velocity = zp_add(a->velocity, left);
    b->velocity = zp_add(b->velocity, right);
    a->pose.p = zp_add(a->pose.p, zp_mul(left, dt));
    b->pose.p = zp_add(b->pose.p, zp_mul(right, dt));
    break;
  }
  case ZP_WELD:
  case ZP_REVOLUTE:
    linear(j, zp_mul(d, -1 / dt), dt, DBL_MAX);
    if (j->kind == ZP_WELD) {
      twist(j,
            j->frequency
                ? spring(angle - j->reference, omega, j->frequency, j->damping, dt)
                : (j->reference - angle) / dt,
            dt, DBL_MAX);
    }
    break;
  case ZP_PRISMATIC:
  case ZP_WHEEL: {
    double shift = zp_dot(d, n);
    linear(j, zp_mul(zp_sub(zp_mul(n, shift), d), 1 / dt), dt, DBL_MAX);
    if (j->kind == ZP_PRISMATIC) {
      twist(j, (j->reference - angle) / dt, dt, DBL_MAX);
    } else if (j->frequency > 0) {
      linear(j, zp_mul(n, spring(shift, zp_dot(n, v), j->frequency, j->damping, dt)),
             dt, DBL_MAX);
    }
    break;
  }
  }
  if (j->motor) {
    if (j->kind == ZP_PRISMATIC) {
      ZpVec before = j->impulse;
      linear(j, zp_mul(n, j->speed - zp_joint_speed(j)), dt, j->motor_force * dt);
      j->motor_impulse = zp_dot(n, zp_sub(j->impulse, before));
    } else {
      j->motor_impulse = twist(j, j->speed - omega, dt, j->motor_torque * dt);
    }
  }
  if (j->limited) {
    double q = zp_coordinate(j);
    drive(j, (clamp(q, j->lower, j->upper) - q) / dt, dt);
  }
}
