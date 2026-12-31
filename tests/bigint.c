#include "../bigint.h"
#include <assert.h>
#include <stdlib.h>

static void check(const char *text, unsigned base, int negative) {
  size_t n = strlen(text);
  size_t capacity = ziran_bigint_digits_capacity(n, base);
  size_t bytes = sizeof(ZiranBigInt) + capacity * sizeof(uint32_t);
  ZiranBigInt *value = calloc(1, bytes);
  ZiranBigInt *reference = calloc(1, bytes);
  uint16_t *units = malloc(n * sizeof *units);
  assert(value && reference && units);
  for (size_t i = 0; i < n; i++) {
    unsigned digit = ziran_bigint_digit(text[i]);
    assert(digit < base);
    ziran_bigint_scale(reference, base, digit);
    units[i] = digit >= 10 && i % 2 ? text[i] - 32 : text[i];
  }
  assert(ziran_bigint_parse(value, units, n, base, negative));
  assert(!ziran_bigint_magnitude(value, reference));
  assert(value->negative == (negative && reference->n));
  char *out = malloc(ziran_bigint_text_capacity(value));
  uint32_t *scratch = calloc(value->n, sizeof *scratch);
  assert(out && (scratch || !value->n));
  size_t length = ziran_bigint_to_text(out, scratch, value, base);
  while (*text == '0' && text[1]) {
    text++;
  }
  assert(length == strlen(text) + value->negative);
  assert(!value->negative || out[0] == '-');
  assert(!strcmp(out + value->negative, text));
  assert(!ziran_bigint_magnitude(value, reference));
  free(scratch);
  free(out);
  free(units);
  free(reference);
  free(value);
}

static ZiranBigInt *allocate_integer(size_t words) {
  ZiranBigInt *value = calloc(1, sizeof *value + words * sizeof(uint32_t));
  assert(value);
  return value;
}

static void check_division(const ZiranBigInt *a, const ZiranBigInt *b) {
  ZiranBigInt *q = allocate_integer(a->n);
  ZiranBigInt *r = allocate_integer(b->n + 1);
  ziran_bigint_divide(q, r, a, b);
  assert(q->negative == (q->n && a->negative != b->negative));
  assert(r->negative == (r->n && a->negative));
  assert(!q->n || q->words[q->n - 1]);
  assert(!r->n || r->words[r->n - 1]);
  assert(ziran_bigint_magnitude(r, b) < 0);
  ZiranBigInt *product = allocate_integer(q->n + b->n);
  ZiranBigInt *sum = allocate_integer(q->n + b->n + 1);
  ziran_bigint_product(product, q, b);
  ziran_bigint_sum(sum, product, r, 0);
  assert(!ziran_bigint_compare(sum, a));
  free(sum);
  free(product);
  free(r);
  free(q);
}

static void division_cases(void) {
  ZiranBigInt *a = allocate_integer(64), *b = allocate_integer(32);
  a->n = 3;
  b->n = 2;
  b->words[1] = UINT32_C(0x80000000);
  b->words[0] = UINT32_MAX;
  /* Two add-backs, then a quotient estimate above UINT32_MAX. */
  a->words[2] = UINT32_C(0x7fffffff);
  check_division(a, b);
  a->words[2]++;
  check_division(a, b);
  check_division(b, b);
  uint32_t state = 1;
  for (unsigned k = 0; k < 4096; k++) {
    a->n = k % 65;
    b->n = 1 + k / 65 % 32;
    for (size_t i = 0; i < a->n + b->n; i++) {
      state = state * 1664525u + 1013904223u;
      if (i < a->n) {
        a->words[i] = state;
      } else {
        b->words[i - a->n] = state;
      }
    }
    b->words[b->n - 1] = (b->words[b->n - 1] >> (k % 32)) | 1u;
    a->negative = k & 1;
    b->negative = (k >> 1) & 1;
    check_division(ziran_bigint_trim(a), b);
  }
  free(b);
  free(a);
}

int main(void) {
  division_cases();
  check("0000000000000000000000000000000000000000", 10, 1);
  check("0001000000000000000000000000001", 10, 1);
  check("4294967295", 10, 0);
  check("4294967296", 10, 1);
  check("18446744073709551617", 10, 1);
  for (unsigned base = 2; base <= 36; base++) {
    const char *digits = "0123456789abcdefghijklmnopqrstuvwxyz";
    char text[4322];
    for (size_t i = 0; i < sizeof text - 1; i++) {
      text[i] = digits[(i * 17 + i / 7 + base - 1) % base];
      text[i + 1] = 0;
      if (i < 85 || i == 640 || i == 4320) {
        check(text, base, i % 2);
      }
    }
    memset(text, '0', sizeof text - 1);
    check(text, base, 1);
    text[0] = text[4320] = '1';
    check(text, base, 1);
    uint16_t units[40] = {0};
    ZiranBigInt *value = calloc(
        1, sizeof *value + ziran_bigint_digits_capacity(40, base) * sizeof(uint32_t));
    assert(value);
    for (size_t i = 0; i < 40; i++) {
      units[i] = '1';
    }
    for (size_t i = 0; i < 40; i++) {
      units[i] = base == 36 || i % 2 ? 0x130 : digits[base];
      assert(!ziran_bigint_parse(value, units, 40, base, 0));
      units[i] = '1';
    }
    free(value);
  }
  return 0;
}
