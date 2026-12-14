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
