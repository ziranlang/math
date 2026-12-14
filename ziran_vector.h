#ifndef ZIRAN_VECTOR_H
#define ZIRAN_VECTOR_H
#include "ziran_math.h"
#include <math.h>

typedef ZxMathPoint ZpVec;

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

#endif
