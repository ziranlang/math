#ifndef ZIRAN_POLYGON_H
#define ZIRAN_POLYGON_H

#include <math.h>

/* Streaming single-precision geometry. Callers own vertex storage and decide
 * whether to include a closing edge. No allocation or fixed vertex limit. */
typedef struct {
  float x, y;
} ZxPoint2f;

typedef struct {
  float twice_area, x, y;
} ZxPolygonMoments;

static inline ZxPoint2f zx_point2f_transform(ZxPoint2f p, ZxPoint2f pivot,
                                             ZxPoint2f scale, ZxPoint2f offset,
                                             float cosine, float sine) {
  float x = (p.x - pivot.x) * scale.x, y = (p.y - pivot.y) * scale.y;
  if (cosine != 1 || sine != 0) {
    float rx = cosine * x - sine * y;
    y = sine * x + cosine * y;
    x = rx;
  }
  return (ZxPoint2f){offset.x + x + pivot.x, offset.y + y + pivot.y};
}

static inline float zx_point2f_distance2(ZxPoint2f a, ZxPoint2f b) {
  float x = a.x - b.x, y = a.y - b.y;
  return x * x + y * y;
}

static inline int zx_horizontal_crossing(ZxPoint2f a, ZxPoint2f b, ZxPoint2f p) {
  if ((a.y > p.y) == (b.y > p.y)) {
    return 0;
  }
  return p.x < (b.x - a.x) / (b.y - a.y) * (p.y - a.y) + a.x;
}

static inline void zx_polygon_edge(ZxPolygonMoments *m, ZxPoint2f a, ZxPoint2f b) {
  float cross = a.x * b.y - b.x * a.y;
  m->twice_area += cross;
  m->x += (a.x + b.x) * cross;
  m->y += (a.y + b.y) * cross;
}

static inline ZxPoint2f zx_polygon_centroid(ZxPolygonMoments m) {
  float area = m.twice_area * 0.5f;
  if (m.twice_area == 0) {
    return (ZxPoint2f){0, 0};
  }
  return (ZxPoint2f){m.x / (6 * area), m.y / (6 * area)};
}

static inline ZxPoint2f zx_triangle_centroid(ZxPoint2f a, ZxPoint2f b, ZxPoint2f c) {
  return (ZxPoint2f){(a.x + b.x + c.x) / 3, (a.y + b.y + c.y) / 3};
}

static inline float zx_triangle_area(ZxPoint2f a, ZxPoint2f b, ZxPoint2f c) {
  return (float)fabs((a.x - c.x) * (b.y - a.y) - (a.x - b.x) * (c.y - a.y)) * 0.5f;
}

static inline float zx_triangle_turn(ZxPoint2f a, ZxPoint2f b, ZxPoint2f c) {
  return (b.x - a.x) * (c.y - b.y) - (c.x - b.x) * (b.y - a.y);
}

/* The caller selects the degeneracy tolerance in coordinate units squared. */
static inline int zx_triangle_center(ZxPoint2f a, ZxPoint2f b, ZxPoint2f c,
                                     float tolerance, ZxPoint2f *out) {
  float det = zx_triangle_turn(a, b, c);
  if (det == 0 || fabs(det) < tolerance) {
    return 0;
  }
  float aa = a.x * a.x + a.y * a.y;
  float bb = b.x * b.x + b.y * b.y;
  float cc = c.x * c.x + c.y * c.y;
  out->x = (aa * (b.y - c.y) + bb * (c.y - a.y) + cc * (a.y - b.y)) / (2 * det);
  out->y = (aa * (c.x - b.x) + bb * (a.x - c.x) + cc * (b.x - a.x)) / (2 * det);
  return 1;
}

/* Intersection of perpendicular bisectors, with a separate vertical-line
 * case when a segment is within the given tolerance of horizontal. */
static inline float zx_triangle_radius(ZxPoint2f a, ZxPoint2f b, ZxPoint2f c,
                                       float tolerance) {
  ZxPoint2f ab = {(a.x + b.x) * 0.5f, (a.y + b.y) * 0.5f};
  ZxPoint2f bc = {(b.x + c.x) * 0.5f, (b.y + c.y) * 0.5f};
  ZxPoint2f center;
  if (fabs(b.y - a.y) < tolerance) {
    center.x = ab.x;
    center.y = -(c.x - b.x) / (c.y - b.y) * (center.x - bc.x) + bc.y;
  } else {
    float first = -(b.x - a.x) / (b.y - a.y);
    if (fabs(c.y - b.y) < tolerance) {
      center.x = bc.x;
    } else {
      float second = -(c.x - b.x) / (c.y - b.y);
      center.x = (first * ab.x - second * bc.x + bc.y - ab.y) / (first - second);
    }
    center.y = first * (center.x - ab.x) + ab.y;
  }
  return (float)sqrt(zx_point2f_distance2(a, center));
}

/* The two components give the weights at b and c. The weight at a is the
 * remainder. Singular triangles produce non-finite components. */
static inline ZxPoint2f zx_barycentric2f(ZxPoint2f p, ZxPoint2f a, ZxPoint2f b,
                                         ZxPoint2f c) {
  float x = b.x - a.x, y = b.y - a.y, u = c.x - a.x, v = c.y - a.y;
  float dx = p.x - a.x, dy = p.y - a.y;
  float bb = x * x + y * y, bc = x * u + y * v, cc = u * u + v * v;
  float pb = dx * x + dy * y, pc = dx * u + dy * v;
  float det = bb * cc - bc * bc;
  return (ZxPoint2f){(cc * pb - bc * pc) / det, (bb * pc - bc * pb) / det};
}

static inline float zx_barycentric_value(ZxPoint2f w, float a, float b, float c) {
  return (1 - w.x - w.y) * a + w.x * b + w.y * c;
}

static inline float zx_lowest_positive_root(float a, float b, float c) {
  if (a == 0) {
    if (b == 0) {
      return NAN;
    }
    float x = -c / b;
    return x > 0 ? x : NAN;
  }
  float d = b * b - 4 * a * c;
  if (d < 0) {
    return NAN;
  }
  float root = (float)sqrt(d), inv = 1 / (2 * a);
  float x = (-b - root) * inv, y = (-b + root) * inv;
  if (x > 0 && (!(y > 0) || x < y)) {
    return x;
  }
  return y > 0 ? y : NAN;
}
#endif
