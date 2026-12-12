#ifndef ZIRAN_BATCH_H
#define ZIRAN_BATCH_H
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>

typedef struct {
  float a, b, c, d, e, f;
} ZmAffine;

typedef struct {
  float r, g, b, a;
} ZmColor;

typedef struct {
  double x, y, width, height, source_width, source_height;
} ZmRegion;

typedef struct {
  ZmAffine matrix;
  ZmColor tint;
  ZmRegion region;
} ZmSprite;

typedef struct {
  size_t first, count;
} ZmRange;

static inline size_t zm_visible(ZmRange range, size_t count) {
  if (range.first >= count) {
    return 0;
  }
  count -= range.first;
  return range.count && range.count < count ? range.count : count;
}

static inline ZmColor zm_tint(ZmColor a, ZmColor b) {
  return (ZmColor){a.r * b.r, a.g * b.g, a.b * b.b, a.a * b.a};
}

static inline ZmAffine zm_concat(ZmAffine p, ZmAffine q) {
  return (ZmAffine){p.a * q.a + p.c * q.b,       p.b * q.a + p.d * q.b,
                    p.a * q.c + p.c * q.d,       p.b * q.c + p.d * q.d,
                    p.a * q.e + p.c * q.f + p.e, p.b * q.e + p.d * q.f + p.f};
}

/* Retain grown storage for recurring batches. The caller owns and frees it. */
static inline void *zm_reserve(void *data, size_t *capacity, size_t count,
                               size_t stride) {
  if (count <= *capacity) {
    return data;
  }
  size_t next = *capacity && *capacity <= SIZE_MAX / 2 ? *capacity * 2 : count;
  if (next < count) {
    next = count;
  }
  if (!stride || next > SIZE_MAX / stride) {
    return NULL;
  }
  void *p = realloc(data, next * stride);
  if (p) {
    *capacity = next;
  }
  return p;
}

typedef enum { ZM_FAN, ZM_STRIP, ZM_TRIANGLES, ZM_POINTS } ZmTopology;

/* Translate a triangle-list corner into a source index with consistent winding. */
static inline size_t zm_corner(ZmTopology mode, size_t i) {
  size_t face = i / 3, k = i % 3;
  if (mode == ZM_FAN) {
    return k ? face + k : 0;
  }
  if (mode == ZM_STRIP) {
    return face + ((face & 1) && k < 2 ? 1 - k : k);
  }
  return i;
}
#endif
