#ifndef ZIRAN_DISTRIBUTION_H
#define ZIRAN_DISTRIBUTION_H

/* Streaming single-precision cumulative distribution. The caller owns
 * the intervals and can use a non-contiguous frequency table. */
typedef struct {
  float total, cumulative;
} ZxDistributionf;

static inline void zx_distribution_add(ZxDistributionf *d, float interval) {
  d->total += interval;
}

static inline float zx_distribution_next(ZxDistributionf *d, float interval) {
  d->cumulative += interval / d->total;
  return d->cumulative;
}

/* Search [begin, end) in a nondecreasing table. A tied or unordered
 * comparison stops at the current bracket, allowing callers to decide
 * which end to select. */
typedef struct {
  int begin, end;
} ZxFrequencyRange;

static inline int zx_frequency_mid(ZxFrequencyRange range) {
  return range.begin + (range.end - range.begin - 1) / 2;
}

static inline int zx_frequency_step(ZxFrequencyRange *range, float p, float frequency) {
  int mid = zx_frequency_mid(*range);
  if (p < frequency) {
    range->end = mid;
  } else if (p > frequency) {
    range->begin = mid + 1;
  } else {
    return 0;
  }
  return range->begin < range->end;
}
#endif
