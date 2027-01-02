# Changelog

## Unreleased
- Match binary64 decimal logarithms from the Linux Rust toolchain in portable C programs.
- Improve erf, erfc, gamma, log gamma, hypot, atan2 and tanh precision for compiled programs.
- Expose scalar decomposition, bit conversion, Bessel and fast inverse error functions to compiled programs, including subnormal tail probabilities.
- Add single-rounding conversion for short decimal inputs to the C99 math core. Convert big integers in groups of digits or directly by bits. Divide big integers one word at a time.
- Predict constant motion with exact step rounding and skip separated rows and columns in collision checks.
- Share integer-order Bessel J, Y and K functions with C99 callers.
- Add double-precision vector rotation, projection and axis-angle conversion to the C99 headers.
- Add single-precision cumulative distribution, polygon, line intersection, segment projection, affine, matrix and quaternion operations to the C99 headers. An inverse 4×4 matrix keeps the sign of its zeros.
- `ziran_shortest_digits` finds the digits of numbers with up to seven decimals directly, several times as fast.
- Restore the TypeScript types of `math/range`.
- Add `libm.h`, portable binary64 elementary functions from musl 1.2.6 with
  FMA contraction disabled and canonical NaN results, so every host and the
  Ziran C frontend return the same bits. `ziran_scalar` uses them instead of
  the host C library. `acosh` returns NaN for all negative inputs, fixing
  musl's finite results for -2^26 < x <= -2.

- Add `ziran_exact_digits`, every decimal digit of a double, and
  `ziran_round_digits`, rounding them to a digit position with ties to
  even. Together they give the exact digits C's `printf` writes for `%e`,
  `%f` and `%g` at any precision, without the host's printf or locale.

- Accept base-4 and base-32 integers in the shared exact radix converter, fixing
  ECMAScript `parseInt` callers while preserving digit validation and rounding.

- Extract exact finite binary64 summation into caller-owned `sum.h`. Round once
  to nearest with ties to even, expose zero sign explicitly, reject nonfinite
  or over-capacity inputs without mutation, and allow repeated result reads.

- Add `digits.h`, exact shortest round-trip decimal digits for binary64 values,
  and `ziran_bigint_scale` for in-place multiply-add.

- Add `bigint.h`, the base-2^32 big-integer arithmetic previously embedded in
  the ZX runtime, with caller-allocated results for JavaScript BigInt, Python
  int and Temporal consumers.

- Share the caller-owned xoshiro256** generator in `random.h` between math and
  Lua, preserving exact seeded output and the public math ABI.

- Extract portable value-vector arithmetic from the Three adapter into
  `ziran_vector3.h`, sharing addition, subtraction, scaling, dot/cross products,
  length and normalization with compatibility consumers.

- Add `range.h` and `range.plan` to compute clipped index ranges in either direction.

- Declare BSD-3-Clause in the package manifest and include the license in the package.

- Share portable `ziran_vector.h` operations between physics and other ZX
  modules. Existing physics callers still include `ziran_physics.h`.

- Add reusable C rigid body geometry, collision and constraint solvers,
  SSE2 point transforms on x86-64, and affine drawing batch primitives.

- Add shared row-major matrix composition/inversion and Bézier evaluation,
  derivatives, segments and recursive control-polygon subdivision.

- Compile the public numeric implementation into ZX through direct C imports.
  Keep existing native callers on the same shared numeric C functions.
