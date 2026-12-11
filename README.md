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
