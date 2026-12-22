#include "range.h"
#include <math.h>
#include <zx.h>

static int read_integer(Value input, long long *out) {
  if (!zxv_is_number(input)) {
    return 0;
  }
  double value = zx_number(input);
  if (!isfinite(value) || fabs(value) > 9007199254740991.0 || floor(value) != value) {
    return 0;
  }
  *out = (long long)value;
  return 1;
}

static int present(Value value) {
  return !zxv_equal(value, zxv_undefined()) && !zxv_equal(value, zxv_null());
}

static Value plan(Value context, Value args) {
  (void)context;
  Value start = zx_get(args, 2), stop = zx_get(args, 3);
  int has_start = present(start), has_stop = present(stop);
  long long length, step, lo = 0, hi = 0;
  ZxRange range = {0};
  int ok = read_integer(zx_get(args, 0), &length) &&
           read_integer(zx_get(args, 1), &step) &&
           (!has_start || read_integer(start, &lo)) &&
           (!has_stop || read_integer(stop, &hi)) &&
           zx_range_plan(length, has_start, lo, has_stop, hi, step, &range);
  return zx_props("ok", zx_bool(ok), "first", (double)range.first, "stop",
                  (double)range.stop, "step", (double)range.step, "count",
                  (double)range.count);
}

static void zx_module_init(void) {
  zxv_type_source(
      "export declare const plan: (length: number, step: number, start?: number "
      "| null, stop?: number | null) => { ok: boolean; first: number; stop: "
      "number; step: number; count: number; };\n");
  zxv_export(
      "plan", zxv_bind(plan, zx_null()));
}
