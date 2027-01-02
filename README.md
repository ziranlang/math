# Math

`ziran_precise.h` provides C99 programs with compensated `hypot` and
`atan2` and a sign-dependent `expm1` formula for `tanh`. The angle table
contains the rounded values and residuals of `atan(k/16)` computed with
mpmath at 100 decimal digits. `tests/precise.c` checks quadrant boundaries,
extreme scales, special values and binary64 rounding. These functions use
the C99 adapter’s elementary operations, leaving the ZX opcodes unchanged.

`ziran_erf.h` uses the [fdlibm error functions](https://netlib.org/fdlibm/s_erf.c)
with paired polynomial terms and a split exponential in the tail.
`ziran_log_gamma.h` uses [fdlibm](https://netlib.org/fdlibm/e_lgamma_r.c)
near 1 and the minimum. Near 2 it uses a series with coefficients evaluated
from the zeta function using [DLMF 5.7.3](https://dlmf.nist.gov/5.7.E3).
Both headers preserve the SunSoft license notice. `tests/erf.c` and
`tests/log_gamma.c` check high-precision reference values.

`special.h` evaluates inverse erf and erfc with the AS 241 rational
approximations from Go 1.27.4 `src/math/erfinv.go` (BSD-3-Clause, see
`LICENSE`). The central branch retains the original signed argument. The
complementary tail branch takes the logarithm of the supplied probability
directly, so the smallest positive binary64 inputs still give finite values.
`tests/special.c` checks high-precision reference values, poles and domain errors.

`ziran_bessel.h` evaluates `ziran_bessel(x, n, kind)` for unsigned integer
orders and finite positive arguments. Use `'J'`, `'Y'` or `'K'`. J includes
zero by continuity. Other arguments outside the domain return NaN.
The operation uses constant storage and work linear in the order. Callers
handle signed arguments, signed orders, poles, infinities and error reporting.

The implementation extracts the BSD-3-Clause Ziran Formula routines from
`functions/bessel.c` at `80a7d249ef10cd9465399df59647ba7a7aa07557`.
It evaluates the integral with real components and computes small J without
a spreadsheet gamma dependency. The existing musl 1.2.6 subset in `libm.h`
supplies elementary operations and has no integer-order Bessel entry.
See the [NIST series](https://dlmf.nist.gov/10.8), [recurrences](https://dlmf.nist.gov/10.6)
and [computation methods](https://dlmf.nist.gov/10.74). `tests/bessel.c`
checks values on both sides of the series boundary and the order transition.

`ziran_distribution.h` accumulates single-precision probabilities in input order.
Start `ZxDistributionf` at zero and call `zx_distribution_add` for every weight
before calling `zx_distribution_next` once per weight. For unnormalized sums,
start with a total of one and skip the first pass. See `tests/distribution.c`
for how to search a caller-owned frequency table and detect ties.

`ziran_polygon.h` processes one single-precision edge at a time. Initialize
`ZxPolygonMoments` to zero and feed every edge including the closing edge to
`zx_polygon_edge`. Half of `twice_area` gives signed area. `zx_polygon_centroid`
returns the origin for zero area. The header also provides triangle centers,
barycentric interpolation, ray crossings and point transforms.
`zx_segment_projection` clamps a projected point to the segment. With
`normalize` set it projects along a unit direction. `zx_line_crossing`
constrains zero, one or both line parameters to the unit interval and leaves
the output unchanged on a miss. See `tests/polygon.c`.

`ziran_matrix3.h` provides single-precision 2D affine transforms and column-major
3×3 matrices. Both use column vectors. Products and inverses allow in-place
updates. An inverse returns zero for a singular input and leaves the destination
unchanged. The rotation helper takes the axis and the cosine and sine of the angle.

`ziran_matrix4.h` provides column-major 4×4 products, determinants and
inverses. `zx_mat4f_inverse` accepts its input by value, so the output may
alias it. A singular matrix leaves the output unchanged. `tests/matrix4.c`
checks both multiplication orders and inversion of a projective transform.

`ziran_quaternion.h` stores the scalar component last in `ZxQuatf`. It supports
Hamilton products, conjugation and rotation of a vector by a unit quaternion.
The vector operation scales by the squared norm when given a non-unit input.
`zx_quatf_matrix` and `zx_quatf_from_matrix` convert between unit quaternions
and column-major rotation matrices. The two signs of a quaternion represent
the same rotation. `tests/quaternion.c` checks both conversion directions.

## Exact finite binary64 sums

`sum.h` provides `ZiranSum`, `ziran_sum_init`, `ziran_sum_add` and
`ziran_sum_result`. The caller owns 552 bytes of storage; the core allocates
nothing and depends only on C99 headers. Finite binary64 inputs accumulate
exactly, including cancellation after intermediate magnitudes exceed `DBL_MAX`.
The result rounds once to nearest with ties to even. Reading a result does not
consume the accumulator. For an exact zero, the caller explicitly chooses its
sign with the result function's second argument.

`ziran_sum_add` returns zero, without mutation, for a nonfinite input or after
`UINT64_MAX` accepted inputs. Input conversion, iterables, infinity/NaN policy,
errors and language-specific zero-sign rules belong to adapters. A C99 caller
can include this header directly; the ZX `Math.sumPrecise` adapter calls the
same core. `tests/sum.c` checks rounding, subnormals, cancellation, rejection
and reading an accumulator before adding more inputs.

The core requires IEEE binary64 with the same byte order as `uint64_t`. A C99
compile-time size/radix/precision/exponent check rejects unsupported layouts
before copying representation bits. The 68-word magnitudes cover 2098 input
bits plus 64 count bits. Language input-count limits belong to adapters.

The implementation is extracted from the existing BSD-3-Clause Ziran
`src/zx/math_namespace.h` at SDK revision `5394118c1`; it introduces no imported
algorithm. The reuse review also checked [xsum](https://gitlab.com/radfordneal/xsum)
(MIT, copyright through 2024) and [CPython 3.14.0 fsum](https://github.com/python/cpython/blob/v3.14.0/Modules/mathmodule.c)
(PSF license). xsum offers more elaborate accumulators; CPython's wrapper depends
on Python objects. The existing bounded integer accumulator already fits the
portable C99 and ZX callers. The [ECMAScript sumPrecise specification](https://tc39.es/ecma262/multipage/numbers-and-dates.html#sec-math.sumprecise)
is a compatibility reference, not the core's input or error contract.

`math.ts` exposes the 13 numeric helpers through direct imports from `numeric.c`.
The C implementation compiles into ZX and runs with the native or browser ZX
engine. TypeScript contains the typed bindings; `numeric.c.d.ts` provides editor
declarations for the C imports.

The API preserves its integer-helper conventions: `pow` accepts whole
non-negative exponents and returns zero for negative exponents; `isqrt` returns
the floor square root; `div_ceil` rounds toward positive infinity and returns
zero for a zero divisor; `lerp` takes a percentage from 0 to 100; `half` rounds
toward zero.

`native.c` exposes the same C functions to existing `math.*` native callers.
`ziran_math.h` also exposes the shared xoshiro PRNG, Perlin noise and color
conversion core in `math.c`. Those C sources compile directly into portable ZX.

## Simulation and drawing primitives

`ziran_vector.h` defines the shared two-dimensional vector type, arithmetic,
length, dot product, cross product and rotation. Portable callers can include
this header independently of the shape and constraint data structures.

`ziran_physics.h` exposes the geometry, rigid body and constraint functions in
`geometry.c`, `dynamics.c` and `constraints.c`. Link with libm. Distances are in
metres, angles in radians and time in seconds. The caller owns shape points,
bodies, joint state and contact storage. `zp_sweep` sorts bounding boxes in
place and visits overlapping pairs from different bodies. `zp_intersect` tests
convex parts and `zp_collide` resolves one contact point. Integrate with
`zp_integrate` and step each constraint with `zp_solve`. `zp_translation` predicts
an isolated body's final position when integration changes only its position.
The caller must rule out contacts and constraints before applying that result.
The x86-64 transform
loop uses SSE2. Define `ZP_PORTABLE` to compare with the scalar C implementation.

`ziran_batch.h` provides affine transforms, tint multiplication, sprite storage,
draw ranges and triangle indexing. These headers require no graphics context,
Lua VM or LÖVE module.

## Bounded index ranges

`range.c` exports `plan(length, step, start?, stop?)`. Omit a bound or pass
`null` to use the corresponding end of the sequence. The stop is exclusive.
Negative bounds count from the end, and out-of-range bounds are clipped.
`plan(6, -2)` selects 5, 3, 1. An explicit stop of −1 names index 5, so
`plan(6, -2, 5, -1)` selects nothing. Use `first + i * step` for
`0 <= i < count` after checking `ok`. A zero step, negative length or
non-safe integer gives `ok = false`. An empty selection has `ok = true`.

C99 callers include `range.h` and pass integer bounds with separate presence
flags to `zx_range_plan`. It returns 1 on success and 0 for invalid inputs.
The calculation uses constant space and handles the full signed `long long`
range without negating the step or advancing beyond the final index.

The arithmetic comes from the BSD-3-Clause Ziran `python/buffers.c` and
`numpy/py_numpy.h` implementations. The reference checks used
[CPython 3.13.1 slice handling](https://github.com/python/cpython/blob/v3.13.1/Objects/sliceobject.c)
(PSF license) and [NumPy 2.2.4 iterators](https://github.com/numpy/numpy/blob/v2.2.4/numpy/_core/src/multiarray/iterators.c)
(BSD-3-Clause). Both rely on Python objects. The shared implementation uses
only C99 integer arithmetic. Adapters own input conversion and exceptions.

## Caller-owned random state

`random.h` contains the shared xoshiro256**/splitmix64 implementation already
used by `math.c` (Ziran BSD-3-Clause). Lua now calls that same C99 core instead
of carrying another generator. `ZxRandom` owns four 64-bit state words; call
`zx_random_seed` before `zx_random_unit`, which produces a binary64 in [0, 1).
Separate states can be interleaved. The existing `ZxMathRandom` and public
`zx_math_random_*` functions preserve their ABI and exact seeded sequence.
Consumers choose default seeds, seed conversion and distribution/range policy.
This is a deterministic generator, not a cryptographic random source.

## Big integers

`bigint.h` holds sign-and-magnitude integers in base-2^32 limbs (Ziran
BSD-3-Clause), moved out of the ZX runtime so JavaScript `BigInt`, Python `int`
and Temporal nanosecond arithmetic share one implementation. It provides digit
parsing in bases 2–36, text output, exact binary64 conversion in both
directions, comparison, addition, subtraction, multiplication, truncating
division with remainder, two's-complement windows, signed and unsigned width
decoding, arithmetic shifts and bitwise AND/OR/XOR. Functions never allocate:
the caller passes zero-filled storage of the capacity each one names.
Whitespace, prefixes, sign rules, size limits, error types and messages belong
to each language adapter.

Integer text conversion reuses the C99 limb scaling operation for groups of
up to nine decimal digits and divides by the same radix for output. Other
bases use the largest group that fits in one limb. Power-of-two bases pack
and unpack bits directly, including digits that cross limb boundaries.

Truncating division reuses the single-word division used for text output.
For wider divisors the C99 core normalizes both magnitudes and computes
one quotient word per step. The two result buffers hold the working digits,
so division needs no additional allocation or wider integer type.

## Shortest decimal digits

`digits.h` produces the fewest significant decimal digits that read back as
the same binary64 value (Ziran BSD-3-Clause). It runs the exact free-format
algorithm of Steele & White and Burger & Dybvig on `bigint.h`, so it needs
neither the host's `printf` nor its locale. Among equally short candidates it
picks the closest, with ties to an even last digit, as ECMAScript
`Number::toString` and Python `repr` require. `ziran_shortest_digits` returns
the digits and a decimal exponent; signs, notation and special values belong
to each language adapter.

`scalar.h` supplies value-free half-up rounding, sign preservation, modulo-u32
conversion and leading-zero counts. Adapters own argument conversion. Integer
`pow` rejects nonfinite or fractional exponents with NaN; `gcd`, `lcm` and
`isqrt` reject nonfinite inputs with NaN instead of entering unbounded loops.
`isqrt` supports finite binary64 inputs beyond the former 32-bit bound.
Binary16/binary32 rounding reuses the existing BSD-3-Clause
`ziran/bytes` IEEE-754 core rather than introducing another float packer.

## Portable elementary functions

`libm.h` provides `ziran_sin`, `ziran_cos`, `ziran_tan`, `ziran_asin`,
`ziran_acos`, `ziran_atan`, `ziran_atan2`, `ziran_sinh`, `ziran_cosh`,
`ziran_tanh`, `ziran_asinh`, `ziran_acosh`, `ziran_atanh`, `ziran_exp`,
`ziran_expm1`, `ziran_log`, `ziran_log1p`, `ziran_log2`, `ziran_log10`,
`ziran_pow`, `ziran_cbrt` and `ziran_hypot`. Each returns the same bits on
every host. `ziran_scalar` calls them, so the native engine, AOT executables,
the engine compiled to WebAssembly and the browser script runtime share one
math library. The browser runtime reaches it through the image reader. The host
C library supplies only operations IEEE 754 defines exactly: `sqrt`, `fabs`,
`floor`, `scalbn` and `isnan`. Every NaN result is the quiet NaN
`0x7ff8000000000000`; `ziran_canonical_nan` applies the same rule elsewhere.
Domain errors, exceptions and API names belong to adapters.

The header requires binary64 evaluation (`FLT_EVAL_METHOD` 0) and rejects
`-ffast-math`. It disables multiply-add contraction in its own functions, so a
target with FMA rounds like one without. Clang uses the standard pragma and GCC
uses `optimize("fp-contract=off")`. Clang's `-ffp-contract=fast` overrides the
pragma, so builds must not pass it.

`tests/libm.c` checks correctly rounded reference values, signed zeros,
infinities and NaN results, plus digests of every result bit over 4,096
generated and 27 special inputs per function (729 pairs for two-operand
functions). The same file passes with GCC and Clang with and without FMA, with
MinGW under Wine, with Emscripten, on all four Android ABIs and with the Ziran
C frontend.

The algorithms and constants are musl 1.2.6 `src/math` (MIT). Trigonometric,
inverse, hyperbolic, `cbrt`, `hypot`, `log10`, `log1p` and `expm1` come from
FreeBSD msun under Sun's notice. `exp`, `log`, `log2` and `pow` come from Arm's
optimized routines (MIT). [LICENSE-musl.txt](LICENSE-musl.txt) carries the
notices. Other options reviewed:

- glibc: LGPL, and selects FMA variants per CPU.
- FreeBSD msun directly: the same older algorithms, without Arm's ~0.52 ulp
  `exp`, `log` and `pow`.
- CORE-MATH: correctly rounded, but needs `fma`, 128-bit integers and much
  larger tables.
- V8's fdlibm port: C++.

musl is C99, allocation-free and was already the library behind the
WebAssembly engine.

Mechanical changes from musl:

- Configuration is resolved for binary64 without FMA: `double_t` becomes
  `double`, and the FMA paths and long-double tables are removed.
- The large argument reduction keeps only 53-bit precision.
- Functions become `static inline` with a `ziran_libm_` prefix, and file
  constants move into the functions that use them.
- Evaluations that only raise exception flags are dropped.
- The medium case of the pi/2 reduction jumps to a function-level label,
  because the Ziran C frontend requires labels in an enclosing block.

There are two intended differences. Public functions return the canonical NaN.
`acosh` returns NaN for every negative input, where musl 1.2.6 returns finite
values for -2^26 < x <= -2. Otherwise the results match musl bit for bit on
200,000 generated inputs per function.

Where results differ from glibc 2.41, the maximum errors against a 200-bit
reference are:

| Function | Ziran | glibc |
| --- | --- | --- |
| `cbrt` | 0.65 ulp | 2.24 ulp |
| `log10` | 0.50 ulp | 0.57 ulp |
| `sinh` | 0.81 ulp | 0.85 ulp |
| `tanh` | 1.22 ulp | 1.79 ulp |
| `exp` | 0.508 ulp | 0.503 ulp |
| `sin` | 0.74 ulp | 0.50 ulp |

`decimal.h` converts validated unsigned decimal digits and a power of ten into
binary64 with one nearest-even rounding. It reuses `bigint.h` integer operations
and the scaling helpers in `digits.h`, with bounded stack storage and a sticky
bit for input beyond 1100 significant digits. `ziran_radix_integer` performs the
same rounding for base-2, base-4, base-8, base-16 and base-32 integers without
allocating. Adapters own whitespace, signs, prefixes, grammar and special values.
This extends the existing Ziran BSD-3-Clause exact integer core; no third-party
code was copied.
