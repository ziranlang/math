import {
  zx_math_twice,
  zx_math_abs,
  zx_math_sign,
  zx_math_min,
  zx_math_max,
  zx_math_clamp,
  zx_math_pow,
  zx_math_gcd,
  zx_math_lcm,
  zx_math_isqrt,
  zx_math_div_ceil,
  zx_math_lerp,
  zx_math_half
} from "./numeric.c";

export const twice: (value: number) => number = zx_math_twice;
export const abs: (value: number) => number = zx_math_abs;
export const sign: (value: number) => number = zx_math_sign;
export const min: (a: number, b: number) => number = zx_math_min;
export const max: (a: number, b: number) => number = zx_math_max;
export const clamp: (value: number, low: number, high: number) => number =
  zx_math_clamp;

// Whole non-negative exponents; negative exponents return 0.
export const pow: (base: number, exponent: number) => number = zx_math_pow;
export const gcd: (a: number, b: number) => number = zx_math_gcd;

// Least common multiple; 0 for any zero argument.
export const lcm: (a: number, b: number) => number = zx_math_lcm;

// Floor square root; negative inputs return 0.
export const isqrt: (value: number) => number = zx_math_isqrt;

// Division toward positive infinity; 0 for a zero divisor.
export const div_ceil: (a: number, b: number) => number = zx_math_div_ceil;

// Linear interpolation; t is a percentage from 0 to 100.
export const lerp: (a: number, b: number, t: number) => number = zx_math_lerp;

// Integer half, rounded toward zero.
export const half: (value: number) => number = zx_math_half;
