import { native } from "ziran/host";

export const twice: (value: number) => number = native("math.twice");

export const abs: (value: number) => number = native("math.abs");

export const sign: (value: number) => number = native("math.sign");

export const min: (a: number, b: number) => number = native("math.min");

export const max: (a: number, b: number) => number = native("math.max");

export const clamp: (value: number, low: number, high: number) => number =
  native("math.clamp");

// base raised to a whole non-negative exponent; negative exponents are 0.
export const pow: (base: number, exponent: number) => number = native("math.pow");

export const gcd: (a: number, b: number) => number = native("math.gcd");

// Least common multiple; 0 for any zero argument.
export const lcm: (a: number, b: number) => number = native("math.lcm");

// Floor square root; negative inputs are 0.
export const isqrt: (value: number) => number = native("math.isqrt");

// Division rounding toward positive infinity; 0 for a zero divisor.
export const div_ceil: (a: number, b: number) => number = native("math.div_ceil");

// Linear interpolation; t is a percentage from 0 to 100.
export const lerp: (a: number, b: number, t: number) => number = native("math.lerp");

// Integer half, rounded toward zero.
export const half: (value: number) => number = native("math.half");
