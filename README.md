# Math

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
`zp_integrate` and step each constraint with `zp_solve`. The x86-64 transform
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

## Shortest decimal digits

`digits.h` produces the fewest significant decimal digits that read back as
the same binary64 value (Ziran BSD-3-Clause). It runs the exact free-format
algorithm of Steele & White and Burger & Dybvig on `bigint.h`, so it needs
neither the host's `printf` nor its locale. Among equally short candidates it
picks the closest, with ties to an even last digit, as ECMAScript
`Number::toString` and Python `repr` require. `ziran_shortest_digits` returns
the digits and a decimal exponent; signs, notation and special values belong
to each language adapter.
