#ifndef ZIRAN_LINALG_H
#define ZIRAN_LINALG_H

#include <complex.h>
#include <float.h>
#include <math.h>
#include <stddef.h>

/* Dense row-major C99 kernels. The caller owns all buffers and verifies
 * that dimensions and their products fit in int. Inputs, outputs and work
 * areas are disjoint unless explicitly documented as in-place. */
static inline int ziran_la_min(int x, int y) {
  return x < y ? x : y;
}

static inline int ziran_la_max(int x, int y) {
  return x > y ? x : y;
}

static inline void ziran_la_swap(double *x, double *y) {
  double temp = *x;
  *x = *y;
  *y = temp;
}

static inline void ziran_la_mm(const double complex *a, const double complex *b,
                               double complex *c, int m, int n, int p) {
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < p; j++) {
      double complex sum = 0;
      for (int k = 0; k < n; k++) {
        sum += a[i * n + k] * b[k * p + j];
      }
      c[i * p + j] = sum;
    }
  }
}

static inline void ziran_la_zeye(double complex *x, int n) {
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < n; j++) {
      x[i * n + j] = i == j;
    }
  }
}

static inline void ziran_la_zswap(double complex *a, double complex *b) {
  double complex temp = *a;
  *a = *b;
  *b = temp;
}

/* Avoid squaring the pivot magnitude in complex division. */
static inline double complex ziran_la_quotient(double complex x, double complex y) {
  double a = creal(y), b = cimag(y);
  if (b == 0) {
    return creal(x) / a + I * (cimag(x) / a);
  }
  double scale = fmax(fabs(a), fabs(b));
  a /= scale;
  b /= scale;
  double r = creal(x) / scale, t = cimag(x) / scale, d = a * a + b * b;
  return (r * a + t * b) / d + I * ((t * a - r * b) / d);
}

/* In-place partial-pivot LU. The strict lower triangle holds the multipliers
 * of unit-diagonal L, the rest holds U. Optional pivots[k] is the row exchanged
 * with k. Return the determinant phase (zero for singular input) and log |det|. */
static inline double complex ziran_la_lu_factor(double complex *a, int n, int *pivots,
                                                double *logdet) {
  double complex sign = 1;
  *logdet = 0;
  for (int k = 0; k < n; k++) {
    int best = k;
    for (int i = k + 1; i < n; i++) {
      if (cabs(a[i * n + k]) > cabs(a[best * n + k])) {
        best = i;
      }
    }
    if (pivots) {
      pivots[k] = best;
    }
    if (best != k) {
      for (int j = 0; j < n; j++) {
        ziran_la_zswap(&a[best * n + j], &a[k * n + j]);
      }
      sign = -sign;
    }
    double complex pivot = a[k * n + k];
    if (cabs(pivot) == 0) {
      *logdet = -INFINITY;
      return 0;
    }
    sign *= ziran_la_quotient(pivot, cabs(pivot));
    *logdet += log(cabs(pivot));
    for (int i = k + 1; i < n; i++) {
      double complex f = ziran_la_quotient(a[i * n + k], pivot);
      a[i * n + k] = f;
      for (int j = k + 1; j < n; j++) {
        a[i * n + j] -= f * a[k * n + j];
      }
    }
  }
  return sign;
}

/* Apply a nonsingular factorization to one or more right-hand sides.
 * The n by cols right-hand side is overwritten with its solution. */
static inline void ziran_la_lu_solve(const double complex *a, int n, const int *pivots,
                                     double complex *b, int cols) {
  for (int k = 0; k < n; k++) {
    if (pivots[k] != k) {
      for (int j = 0; j < cols; j++) {
        ziran_la_zswap(&b[k * cols + j], &b[pivots[k] * cols + j]);
      }
    }
  }
  for (int i = 0; i < n; i++) {
    for (int k = 0; k < i; k++) {
      for (int j = 0; j < cols; j++) {
        b[i * cols + j] -= a[i * n + k] * b[k * cols + j];
      }
    }
  }
  for (int i = n - 1; i >= 0; i--) {
    for (int j = 0; j < cols; j++) {
      double complex x = b[i * cols + j];
      for (int k = i + 1; k < n; k++) {
        x -= a[i * n + k] * b[k * cols + j];
      }
      b[i * cols + j] = ziran_la_quotient(x, a[i * n + i]);
    }
  }
}

/* Compute lower L with A = L L*, or upper U with A = U* U. Read only
 * the requested triangle of A. Zero indicates a nonpositive pivot. */
static inline int ziran_la_cholesky(const double complex *m, int n, double complex *x,
                                    int upper) {
  for (int i = 0; i < n * n; i++) {
    x[i] = 0;
  }
  for (int i = 0; i < n; i++) {
    for (int j = 0; j <= i; j++) {
      double complex v = upper ? conj(m[j * n + i]) : m[i * n + j];
      for (int p = 0; p < j; p++) {
        v -= x[i * n + p] * conj(x[j * n + p]);
      }
      if (i == j && creal(v) <= 0) {
        return 0;
      }
      x[i * n + j] = i == j ? sqrt(creal(v)) : ziran_la_quotient(v, x[j * n + j]);
    }
  }
  if (upper) {
    for (int i = 0; i < n; i++) {
      for (int j = 0; j < i; j++) {
        x[j * n + i] = conj(x[i * n + j]);
        x[i * n + j] = 0;
      }
    }
  }
  return 1;
}

/* Binary exponentiation. The base is consumed, work and out each hold n*n. */
static inline void ziran_la_power(double complex *m, int n, unsigned p,
                                  double complex *out, double complex *tmp) {
  double complex *x = out;
  ziran_la_zeye(x, n);
  while (p) {
    if (p % 2) {
      ziran_la_mm(x, m, tmp, n, n, n);
      double complex *z = x;
      x = tmp;
      tmp = z;
    }
    p /= 2;
    if (p) {
      ziran_la_mm(m, m, tmp, n, n, n);
      double complex *z = m;
      m = tmp;
      tmp = z;
    }
  }
  if (x != out) {
    for (int i = 0; i < n * n; i++) {
      out[i] = x[i];
    }
  }
}

/* Householder QR. The lower triangle stores the tails of the reflectors,
 * and tau holds min(m,n) coefficients. Q may be null, or have m rows
 * and either min(m,n) or m columns. */
static inline void ziran_la_householder(double complex *r, int m, int n,
                                        double complex *q, int cols,
                                        double complex *tau) {
  for (int k = 0; k < ziran_la_min(m, n); k++) {
    double tail = 0;
    for (int i = k + 1; i < m; i++) {
      tail = hypot(tail, cabs(r[i * n + k]));
    }
    double complex x = r[k * n + k];
    tau[k] = 0;
    if (!tail && !cimag(x)) {
      continue;
    }
    double beta = -copysign(hypot(cabs(x), tail), creal(x));
    tau[k] = ziran_la_quotient(beta - x, beta);
    for (int i = k + 1; i < m; i++) {
      r[i * n + k] = ziran_la_quotient(r[i * n + k], x - beta);
    }
    r[k * n + k] = beta;
    for (int j = k + 1; j < n; j++) {
      double complex sum = r[k * n + j];
      for (int i = k + 1; i < m; i++) {
        sum += conj(r[i * n + k]) * r[i * n + j];
      }
      sum *= conj(tau[k]);
      r[k * n + j] -= sum;
      for (int i = k + 1; i < m; i++) {
        r[i * n + j] -= sum * r[i * n + k];
      }
    }
  }
  if (!q) {
    return;
  }
  /* Apply the reflectors in reverse to just the requested columns of I.
   * Reduced QR for a tall matrix needs only m*min(m,n) workspace. */
  for (int i = 0; i < m; i++) {
    for (int j = 0; j < cols; j++) {
      q[i * cols + j] = i == j;
    }
  }
  for (int k = ziran_la_min(m, n) - 1; k >= 0; k--) {
    for (int j = k; j < cols; j++) {
      double complex sum = q[k * cols + j];
      for (int i = k + 1; i < m; i++) {
        sum += conj(r[i * n + k]) * q[i * cols + j];
      }
      sum *= tau[k];
      q[k * cols + j] -= sum;
      for (int i = k + 1; i < m; i++) {
        q[i * cols + j] -= sum * r[i * n + k];
      }
    }
  }
}

static inline void ziran_la_rotate(double complex *a, int rows, int cols, int i, int j,
                                   double c, double complex s) {
  for (int r = 0; r < rows; r++) {
    double complex x = a[r * cols + i], y = a[r * cols + j];
    a[r * cols + i] = c * x - conj(s) * y;
    a[r * cols + j] = s * x + c * y;
  }
}

static inline double ziran_la_tangent(double delta, double off) {
  double tau = delta / (2 * off);
  return copysign(1.0, tau) / (fabs(tau) + hypot(1, tau));
}

/* Complete null singular subspaces from canonical basis vectors. Two passes
 * of modified Gram-Schmidt keep the new columns orthogonal to the range. */
static inline void ziran_la_complete(double complex *a, int rows, int cols, int start) {
  int basis = 0;
  for (int j = start; j < cols; j++) {
    double length = 0;
    while (basis < rows && length <= sqrt(DBL_EPSILON)) {
      for (int i = 0; i < rows; i++) {
        a[i * cols + j] = i == basis;
      }
      basis++;
      for (int pass = 0; pass < 2; pass++) {
        for (int k = 0; k < j; k++) {
          double complex dot = 0;
          for (int i = 0; i < rows; i++) {
            dot += a[i * cols + j] * conj(a[i * cols + k]);
          }
          for (int i = 0; i < rows; i++) {
            a[i * cols + j] -= dot * a[i * cols + k];
          }
        }
      }
      length = 0;
      for (int i = 0; i < rows; i++) {
        length = hypot(length, cabs(a[i * cols + j]));
      }
    }
    if (length > 0) {
      for (int i = 0; i < rows; i++) {
        a[i * cols + j] /= length;
      }
    }
  }
}

/* One-sided Jacobi orthogonalizes columns directly, avoiding the loss of
 * relative accuracy from taking eigenvalues of the normal equations. For a
 * wide input work on its conjugate transpose and exchange the two singular bases.
 * Output s is descending. For k=min(m,n), U and V have k columns in
 * reduced mode and are square in full mode. Supply both or neither.
 * Values-only mode uses m*n complex entries of caller-provided work. */
static inline int ziran_la_jacobi_svd(const double complex *a, int m, int n, double *s,
                                      double complex *u, double complex *v, int full,
                                      double complex *work) {
  int rows = ziran_la_max(m, n), cols = ziran_la_min(m, n), stride = full ? rows : cols;
  double complex *x = m >= n ? u : v, *y = m >= n ? v : u;
  int vectors = x != NULL;
  if (!vectors) {
    stride = cols;
    x = work;
  }
  if (y) {
    ziran_la_zeye(y, cols);
  }
  double scale = 0;
  for (int i = 0; i < m * n; i++) {
    if (!isfinite(cabs(a[i]))) {
      return 0;
    }
    scale = fmax(scale, cabs(a[i]));
  }
  if (!scale) {
    scale = 1;
  }
  for (int i = 0; i < rows; i++) {
    for (int j = 0; j < cols; j++) {
      x[i * stride + j] =
          ziran_la_quotient(m >= n ? a[i * n + j] : conj(a[j * n + i]), scale);
    }
  }
  int done = 0;
  for (int sweep = 0; sweep < 80 && !done; sweep++) {
    done = 1;
    for (int p = 0; p < cols; p++) {
      for (int q = p + 1; q < cols; q++) {
        double aa = 0, bb = 0;
        double complex ab = 0;
        for (int i = 0; i < rows; i++) {
          double complex h = x[i * stride + p], k = x[i * stride + q];
          aa += creal(conj(h) * h);
          bb += creal(conj(k) * k);
          ab += conj(h) * k;
        }
        if (cabs(ab) <= DBL_EPSILON * sqrt(aa) * sqrt(bb) * rows || !aa || !bb) {
          continue;
        }
        double t = ziran_la_tangent(bb - aa, cabs(ab)), c = 1 / hypot(1, t);
        double complex rotation = c * t * ziran_la_quotient(ab, cabs(ab));
        ziran_la_rotate(x, rows, stride, p, q, c, rotation);
        if (y) {
          ziran_la_rotate(y, cols, cols, p, q, c, rotation);
        }
        done = 0;
      }
    }
  }
  for (int j = 0; j < cols; j++) {
    double norm = 0;
    for (int i = 0; i < rows; i++) {
      norm = hypot(norm, cabs(x[i * stride + j]));
    }
    s[j] = norm * scale;
    if (vectors && norm) {
      for (int i = 0; i < rows; i++) {
        x[i * stride + j] /= norm;
      }
    }
  }
  for (int j = 0; j < cols; j++) {
    int k = j;
    for (int i = j + 1; i < cols; i++) {
      if (s[i] > s[k]) {
        k = i;
      }
    }
    if (k == j) {
      continue;
    }
    ziran_la_swap(s + j, s + k);
    if (vectors) {
      for (int i = 0; i < rows; i++) {
        ziran_la_zswap(&x[i * stride + j], &x[i * stride + k]);
      }
      for (int i = 0; i < cols; i++) {
        ziran_la_zswap(&y[i * cols + j], &y[i * cols + k]);
      }
    }
  }
  if (vectors) {
    int r = cols;
    while (r && !s[r - 1]) {
      r--;
    }
    ziran_la_complete(x, rows, stride, r);
  }
  return done;
}

/* Form the pseudoinverse from reduced singular vectors, retaining rank columns. */
static inline void ziran_la_pinv(const double complex *u, const double *s,
                                 const double complex *v, int m, int n, int rank,
                                 double complex *pinv) {
  int k = ziran_la_min(m, n);
  for (int i = 0; i < n; i++) {
    for (int j = 0; j < m; j++) {
      pinv[i * m + j] = 0;
      for (int l = 0; l < rank; l++) {
        pinv[i * m + j] += ziran_la_quotient(v[i * k + l] * conj(u[j * k + l]), s[l]);
      }
    }
  }
}

/* Squared Euclidean residual norm for each right hand side. */
static inline void ziran_la_residuals(const double complex *matrix,
                                      const double complex *x, const double complex *y,
                                      int m, int n, int rhs, double *res) {
  for (int j = 0; j < rhs; j++) {
    res[j] = 0;
    for (int i = 0; i < m; i++) {
      double complex err = -y[i * rhs + j];
      for (int l = 0; l < n; l++) {
        err += matrix[i * n + l] * x[l * rhs + j];
      }
      res[j] += creal(conj(err) * err);
    }
  }
}

/* Diagonalize a Hermitian matrix by cyclic Jacobi sweeps. */
static inline int ziran_la_symmetric(double complex *a, int n, double complex *q,
                                     int upper) {
  for (int i = 0; i < n; i++) {
    a[i * n + i] = creal(a[i * n + i]);
    for (int j = 0; j < i; j++) {
      if (upper) {
        a[i * n + j] = conj(a[j * n + i]);
      } else {
        a[j * n + i] = conj(a[i * n + j]);
      }
    }
  }
  ziran_la_zeye(q, n);
  int done = 0;
  for (int sweep = 0; sweep < 80 && !done; sweep++) {
    done = 1;
    for (int p = 0; p < n; p++) {
      for (int r = p + 1; r < n; r++) {
        double x = creal(a[p * n + p]), y = creal(a[r * n + r]),
               off = cabs(a[p * n + r]);
        if (fabs(off) <= DBL_EPSILON * (fabs(x) + fabs(y))) {
          continue;
        }
        double t = ziran_la_tangent(y - x, off), c = 1 / hypot(1, t);
        double complex s = c * t * ziran_la_quotient(a[p * n + r], off);
        a[p * n + p] = x - t * off;
        a[r * n + r] = y + t * off;
        a[p * n + r] = a[r * n + p] = 0;
        for (int i = 0; i < n; i++) {
          if (i != p && i != r) {
            double complex u = a[i * n + p], v = a[i * n + r];
            a[i * n + p] = c * u - conj(s) * v;
            a[p * n + i] = conj(a[i * n + p]);
            a[i * n + r] = s * u + c * v;
            a[r * n + i] = conj(a[i * n + r]);
          }
        }
        ziran_la_rotate(q, n, n, p, r, c, s);
        done = 0;
      }
    }
  }
  for (int j = 0; j < n; j++) {
    int k = j;
    for (int i = j + 1; i < n; i++) {
      if (creal(a[i * n + i]) < creal(a[k * n + k])) {
        k = i;
      }
    }
    if (k == j) {
      continue;
    }
    ziran_la_zswap(&a[j * n + j], &a[k * n + k]);
    for (int i = 0; i < n; i++) {
      ziran_la_zswap(&q[i * n + j], &q[i * n + k]);
    }
  }
  return done;
}

/* Unitary similarity G H G*, accumulating Q G* for the eigenvectors. */
static inline void ziran_la_givens(double complex *h, double complex *q, int n, int i,
                                   int j, double complex x, double complex y) {
  double norm = hypot(cabs(x), cabs(y));
  if (norm == 0) {
    return;
  }
  double complex c = x / norm, s = y / norm;
  for (int k = 0; k < n; k++) {
    double complex u = h[i * n + k], v = h[j * n + k];
    h[i * n + k] = conj(c) * u + conj(s) * v;
    h[j * n + k] = c * v - s * u;
  }
  for (int k = 0; k < n; k++) {
    double complex u = h[k * n + i], v = h[k * n + j];
    h[k * n + i] = c * u + s * v;
    h[k * n + j] = conj(c) * v - conj(s) * u;
    u = q[k * n + i];
    v = q[k * n + j];
    q[k * n + i] = c * u + s * v;
    q[k * n + j] = conj(c) * v - conj(s) * u;
  }
}

/* Hessenberg reduction followed by implicit, shifted QR. Complex shifts allow
 * conjugate eigenpairs of real non-symmetric inputs to deflate independently. */
static inline int ziran_la_schur(double complex *h, double complex *q, int n) {
  ziran_la_zeye(q, n);
  for (int j = 0; j < n - 2; j++) {
    for (int i = n - 1; i > j + 1; i--) {
      if (cabs(h[i * n + j]) == 0) {
        continue;
      }
      ziran_la_givens(h, q, n, i - 1, i, h[(i - 1) * n + j], h[i * n + j]);
      h[i * n + j] = 0;
    }
  }
  for (int hi = n - 1; hi > 0; hi--) {
    int iteration = 0;
    while (1) {
      int lo = hi;
      while (lo > 0 && cabs(h[lo * n + lo - 1]) >
                           DBL_EPSILON * (cabs(h[lo * n + lo]) +
                                          cabs(h[(lo - 1) * n + lo - 1]))) {
        lo--;
      }
      if (lo) {
        h[lo * n + lo - 1] = 0;
      }
      if (lo == hi) {
        break;
      }
      if (++iteration > 120) {
        return 0;
      }
      double complex a = h[(hi - 1) * n + hi - 1], b = h[(hi - 1) * n + hi],
                     c = h[hi * n + hi - 1], d = h[hi * n + hi];
      double complex t = (a - d) / 2.0, r = csqrt(t * t + b * c);
      double complex shift = d + t + (cabs(t + r) < cabs(t - r) ? r : -r);
      if (iteration % 20 == 0) {
        shift = d + cabs(c);
      }
      for (int k = lo; k < hi; k++) {
        double complex x = k == lo ? h[k * n + k] - shift : h[k * n + k - 1];
        double complex y = k == lo ? h[(k + 1) * n + k] : h[(k + 1) * n + k - 1];
        ziran_la_givens(h, q, n, k, k + 1, x, y);
        if (k > lo) {
          h[(k + 1) * n + k - 1] = 0;
        }
      }
    }
  }
  return 1;
}

/* General eigensystem. Overwrite h with its scaled Schur form. Supply n
 * eigenvalues, optional n*n column eigenvectors, and work arrays q[n*n],
 * x[n] and order[n]. Set *nonreal for complex input. On success it also
 * reports conjugate pairs found in real input. */
static inline int ziran_la_general_eig(double complex *h, int n, int *nonreal_out,
                                       double complex *values, double complex *vectors,
                                       double complex *q, double complex *x,
                                       int *order) {
  int nn = n * n, complex_input = *nonreal_out;
  double scale = 0;
  for (int i = 0; i < nn; i++) {
    scale = fmax(scale, cabs(h[i]));
  }
  if (!scale) {
    scale = 1;
  }
  for (int i = 0; i < nn; i++) {
    h[i] = ziran_la_quotient(h[i], scale);
  }
  int ok = ziran_la_schur(h, q, n), nonreal = complex_input;
  for (int j = 0; j < n; j++) {
    if (fabs(cimag(h[j * n + j])) > 64 * DBL_EPSILON) {
      nonreal = 1;
    }
  }
  /* Real input has conjugate pairs. Roundoff in separate QR deflations can
   * leave slightly different real parts. Pair the nearest conjugates, retain
   * a shared real part, and place the positive imaginary member first. */
  for (int i = 0; i < n; i++) {
    order[i] = i;
  }
  if (nonreal && !complex_input) {
    for (int i = 0; i < n; i++) {
      int j = order[i];
      double complex lambda = h[j * n + j];
      if (fabs(cimag(lambda)) <= 64 * DBL_EPSILON) {
        h[j * n + j] = creal(lambda);
        continue;
      }
      if (i + 1 == n) {
        break;
      }
      int best = i + 1;
      double error = INFINITY;
      for (int k = i + 1; k < n; k++) {
        int l = order[k];
        double dist = cabs(h[l * n + l] - conj(lambda));
        if (dist < error) {
          error = dist;
          best = k;
        }
      }
      int l = order[best];
      lambda = (lambda + conj(h[l * n + l])) / 2.0;
      h[j * n + j] = lambda;
      h[l * n + l] = conj(lambda);
      order[best] = order[i + 1];
      order[i] = cimag(lambda) > 0 ? j : l;
      order[i + 1] = cimag(lambda) > 0 ? l : j;
      i++;
    }
  }
  for (int col = 0; col < n && ok; col++) {
    int j = order[col];
    double complex lambda = h[j * n + j];
    values[col] = lambda * scale;
    if (!vectors) {
      continue;
    }
    x[j] = 1;
    for (int i = j - 1; i >= 0; i--) {
      double complex sum = 0, denom = lambda - h[i * n + i];
      for (int k = i + 1; k <= j; k++) {
        sum += h[i * n + k] * x[k];
      }
      if (cabs(denom) < DBL_EPSILON) {
        denom = DBL_EPSILON;
      }
      x[i] = sum / denom;
      double length = cabs(x[i]);
      if (length > 1) {
        for (int k = i; k <= j; k++) {
          x[k] /= length;
        }
      }
    }
    double norm = 0;
    double complex pivot = 0;
    for (int i = 0; i < n; i++) {
      double complex sum = 0;
      for (int k = 0; k <= j; k++) {
        sum += q[i * n + k] * x[k];
      }
      norm = hypot(norm, cabs(sum));
      if (cabs(sum) > cabs(pivot)) {
        pivot = sum;
      }
    }
    double complex phase = conj(pivot) / (cabs(pivot) * norm);
    for (int i = 0; i < n; i++) {
      double complex sum = 0;
      for (int k = 0; k <= j; k++) {
        sum += q[i * n + k] * x[k];
      }
      vectors[i * n + col] = sum * phase;
    }
  }
  *nonreal_out = nonreal;
  return ok;
}

#endif
