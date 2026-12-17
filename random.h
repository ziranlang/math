#ifndef ZIRAN_RANDOM_H
#define ZIRAN_RANDOM_H

#include <stdint.h>

/* xoshiro256** with splitmix64 initialization. State is owned by the caller;
   seed values and distribution/range policy belong to the consumer. */
typedef struct {
  uint64_t words[4];
} ZxRandom;

static inline uint64_t zx_random_splitmix(uint64_t *x) {
  uint64_t z = (*x += 0x9e3779b97f4a7c15ull);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
  return z ^ (z >> 31);
}

static inline void zx_random_seed(ZxRandom *random, uint64_t seed) {
  for (int i = 0; i < 4; i++) {
    random->words[i] = zx_random_splitmix(&seed);
  }
}

static inline uint64_t zx_random_rotate(uint64_t x, int k) {
  return (x << k) | (x >> (64 - k));
}

static inline double zx_random_unit(ZxRandom *random) {
  uint64_t *state = random->words;
  uint64_t result = zx_random_rotate(state[1] * 5, 7) * 9;
  uint64_t t = state[1] << 17;
  state[2] ^= state[0];
  state[3] ^= state[1];
  state[1] ^= state[2];
  state[0] ^= state[3];
  state[2] ^= t;
  state[3] = zx_random_rotate(state[3], 45);
  return (double)(result >> 11) * (1.0 / 9007199254740992.0);
}

#endif
