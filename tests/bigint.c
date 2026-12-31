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

int main(void) {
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
