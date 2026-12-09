#include "ziran_math.h"

#include <math.h>

static uint64_t splitmix(uint64_t *x) {
  uint64_t z = (*x += 0x9e3779b97f4a7c15ull);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
  return z ^ (z >> 31);
}

void zx_math_random_seed(ZxMathRandom *random, uint64_t seed) {
  for (int i = 0; i < 4; i++) {
    random->words[i] = splitmix(&seed);
  }
}

static uint64_t rotate(uint64_t x, int k) {
  return (x << k) | (x >> (64 - k));
}

double zx_math_random_unit(ZxMathRandom *random) {
  uint64_t *state = random->words;
  uint64_t result = rotate(state[1] * 5, 7) * 9;
  uint64_t t = state[1] << 17;
  state[2] ^= state[0];
  state[3] ^= state[1];
  state[1] ^= state[2];
  state[0] ^= state[3];
  state[2] ^= t;
  state[3] = rotate(state[3], 45);
  return (double)(result >> 11) * (1.0 / 9007199254740992.0);
}

double zx_math_random_normal(ZxMathRandom *random, double deviation, double mean) {
  double a = zx_math_random_unit(random), b = zx_math_random_unit(random);
  if (a < 1e-300) {
    a = 1e-300;
  }
  return sqrt(-2 * log(a)) * cos(2 * M_PI * b) * deviation + mean;
}

static const unsigned char permutation[256] = {
    151, 160, 137, 91,  90,  15,  131, 13,  201, 95,  96,  53,  194, 233, 7,   225,
    140, 36,  103, 30,  69,  142, 8,   99,  37,  240, 21,  10,  23,  190, 6,   148,
    247, 120, 234, 75,  0,   26,  197, 62,  94,  252, 219, 203, 117, 35,  11,  32,
    57,  177, 33,  88,  237, 149, 56,  87,  174, 20,  125, 136, 171, 168, 68,  175,
    74,  165, 71,  134, 139, 48,  27,  166, 77,  146, 158, 231, 83,  111, 229, 122,
    60,  211, 133, 230, 220, 105, 92,  41,  55,  46,  245, 40,  244, 102, 143, 54,
    65,  25,  63,  161, 1,   216, 80,  73,  209, 76,  132, 187, 208, 89,  18,  169,
    200, 196, 135, 130, 116, 188, 159, 86,  164, 100, 109, 198, 173, 186, 3,   64,
    52,  217, 226, 250, 124, 123, 5,   202, 38,  147, 118, 126, 255, 82,  85,  212,
    207, 206, 59,  227, 47,  16,  58,  17,  182, 189, 28,  42,  223, 183, 170, 213,
    119, 248, 152, 2,   44,  154, 163, 70,  221, 153, 101, 155, 167, 43,  172, 9,
    129, 22,  39,  253, 19,  98,  108, 110, 79,  113, 224, 232, 178, 185, 112, 104,
    218, 246, 97,  228, 251, 34,  242, 193, 238, 210, 144, 12,  191, 179, 162, 241,
    81,  51,  145, 235, 249, 14,  239, 107, 49,  192, 214, 31,  181, 199, 106, 157,
    184, 84,  204, 176, 115, 121, 50,  45,  127, 4,   150, 254, 138, 236, 205, 93,
    222, 114, 67,  29,  24,  72,  243, 141, 128, 195, 78,  66,  215, 61,  156, 180};

static int hash(int i) {
  return permutation[i & 255];
}

static double fade(double t) {
  return t * t * t * (t * (t * 6 - 15) + 10);
}

static double gradient(int h, double x, double y, double z) {
  int k = h & 15;
  double u = k < 8 ? x : y, v = k < 4 ? y : (k == 12 || k == 14) ? x : z;
  return ((k & 1) ? -u : u) + ((k & 2) ? -v : v);
}

double zx_math_perlin(double x, double y, double z) {
  int X = (int)floor(x), Y = (int)floor(y), Z = (int)floor(z);
  x -= floor(x);
  y -= floor(y);
  z -= floor(z);
  double u = fade(x), v = fade(y), w = fade(z);
  int A = hash(X) + Y, AA = hash(A) + Z, AB = hash(A + 1) + Z;
  int B = hash(X + 1) + Y, BA = hash(B) + Z, BB = hash(B + 1) + Z;
#define LERP(t, a, b) ((a) + (t) * ((b) - (a)))
  double result = LERP(
      w,
      LERP(v, LERP(u, gradient(hash(AA), x, y, z), gradient(hash(BA), x - 1, y, z)),
           LERP(u, gradient(hash(AB), x, y - 1, z),
                gradient(hash(BB), x - 1, y - 1, z))),
      LERP(v,
           LERP(u, gradient(hash(AA + 1), x, y, z - 1),
                gradient(hash(BA + 1), x - 1, y, z - 1)),
           LERP(u, gradient(hash(AB + 1), x, y - 1, z - 1),
                gradient(hash(BB + 1), x - 1, y - 1, z - 1))));
#undef LERP
  return result;
}

double zx_math_color_from_byte(double channel) {
  return channel / 255.0;
}

double zx_math_color_to_byte(double channel) {
  double clamped = channel < 0 ? 0 : channel > 1 ? 1 : channel;
  return floor(clamped * 255 + 0.5);
}
