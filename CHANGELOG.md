# Changelog

## Unreleased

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
