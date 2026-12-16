#ifndef ZIRAN_MATH_RANGE_H
#define ZIRAN_MATH_RANGE_H

/* Half-open, zero-based indices. For 0 <= i < count the index is
 * first + i * step. Advancing once more may overflow for large steps. */
typedef struct {
  long long first, stop, step, count;
} ZxRange;

static inline long long zx_range_bound(long long length, long long index, int reverse) {
  if (index < 0) {
    index += length;
  }
  if (index < 0) {
    return reverse ? -1 : 0;
  }
  if (index >= length) {
    return reverse ? length - 1 : length;
  }
  return index;
}

/* A missing reverse stop is before index zero. An explicit -1 names the
 * last element. Invalid inputs leave the caller's output untouched. */
static inline int zx_range_plan(long long length, int has_start, long long start,
                                int has_stop, long long stop, long long step,
                                ZxRange *out) {
  if (length < 0 || step == 0 || !out) {
    return 0;
  }
  int reverse = step < 0;
  long long first =
      has_start ? zx_range_bound(length, start, reverse) : (reverse ? length - 1 : 0);
  long long end =
      has_stop ? zx_range_bound(length, stop, reverse) : (reverse ? -1 : length);
  long long distance = end - first;
  long long count = 0;
  /* Subtract one unit in the direction of travel. Division uses the signed
   * step directly, so even the most negative step is representable. */
  if (reverse ? distance < 0 : distance > 0) {
    count = 1 + (distance + (reverse ? 1 : -1)) / step;
  }
  out->first = first;
  out->stop = end;
  out->step = step;
  out->count = count;
  return 1;
}

#endif
