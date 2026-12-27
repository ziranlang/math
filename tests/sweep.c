#include "../ziran_physics.h"
#include <assert.h>
#include <stdint.h>
#include <stdio.h>

static void visit(void *context, const ZpProxy *a, const ZpProxy *b) {
  uint64_t *seen = context;
  assert(a->body < b->body);
  uint64_t pair = UINT64_C(1) << (8 * a->body + b->body);
  assert(!(*seen & pair));
  *seen |= pair;
}

int main(void) {
  ZpProxy proxies[8];
  for (size_t i = 0; i < 8; i++) {
    double x = i / 2, y = i == 5 ? 4 : 0;
    proxies[i] = (ZpProxy){.bounds = {{x, y}, {x + 1, y + 1}}, .body = i};
  }
  for (size_t n = 0; n <= 8; n++) {
    uint64_t expected = 0, seen = 0;
    for (size_t i = 0; i < n; i++) {
      for (size_t j = i + 1; j < n; j++) {
        if (zp_overlap(proxies[i].bounds, proxies[j].bounds)) {
          expected |= UINT64_C(1) << (8 * i + j);
        }
      }
    }
    zp_sweep(proxies, n, visit, &seen);
    assert(seen == expected);
  }
  for (size_t i = 0; i < 8; i++) {
    proxies[i].bounds.low.x = proxies[i].bounds.high.x = 7 - i;
  }
  proxies[0].bounds.low.x = 0;
  uint64_t seen = 0;
  zp_sweep(proxies, 8, visit, &seen);
  assert(seen == UINT64_C(0xde));
  puts("PASS ordered, tied, touching and reversed sweep bounds");
  return 0;
}
