# Changelog

## Unreleased

- Add reusable C rigid body geometry, collision and constraint solvers,
  SSE2 point transforms on x86-64, and affine drawing batch primitives.

- Add shared row-major matrix composition/inversion and Bézier evaluation,
  derivatives, segments and recursive control-polygon subdivision.

- Compile the public numeric implementation into ZX through direct C imports.
  Keep existing native callers on the same shared numeric C functions.
