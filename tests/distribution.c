#include "../ziran_distribution.h"
#include <assert.h>
#include <math.h>

static ZxFrequencyRange search(const float *table, int size, float p) {
  ZxFrequencyRange r = {0, size};
  while (r.begin < r.end) {
    int mid = zx_frequency_mid(r);
    assert(mid >= r.begin && mid < r.end);
    if (!zx_frequency_step(&r, p, table[mid])) {
      break;
    }
  }
  return r;
}

int main(void) {
  const float weights[] = {1, 0, 2, 5};
  float table[4];
  ZxDistributionf d = {0};
  for (int i = 0; i < 4; ++i) {
    zx_distribution_add(&d, weights[i]);
  }
  assert(d.total == 8);
  for (int i = 0; i < 4; ++i) {
    table[i] = zx_distribution_next(&d, weights[i]);
  }
  assert(table[0] == .125f && table[1] == .125f && table[2] == .375f && table[3] == 1);
  assert(search(table, 0, .2f).begin == 0);
  assert(search(table, 4, -.1f).begin == 0);
  assert(search(table, 4, .125f).end == 4);
  assert(search(table, 4, .126f).begin == 2);
  assert(search(table, 4, .376f).begin == 3);
  assert(search(table, 4, 1.01f).begin == 4);
  assert(search(table, 4, NAN).end == 4);
  return 0;
}
