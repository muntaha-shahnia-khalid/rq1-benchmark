/* Same arithmetic as the package code, compiled. Build: R CMD SHLIB fast.c */
#include <R.h>
#include <Rinternals.h>
#include <math.h>
#include <string.h>
/* Euclidean distances between the rows of x, as a dist vector */
SEXP fast_dist(SEXP x) {
  SEXP dm = getAttrib(x, R_DimSymbol); int n = INTEGER(dm)[0], p = INTEGER(dm)[1]; double *X = REAL(x);
  double *t = (double *) R_alloc((size_t) n * p, sizeof(double));
  for (int j = 0; j < p; j++) for (int i = 0; i < n; i++) t[(size_t) i * p + j] = X[(size_t) j * n + i];
  SEXP r = PROTECT(allocVector(REALSXP, (R_xlen_t) n * (n - 1) / 2)); double *o = REAL(r);
  for (int i = 0; i < n; i++) { R_CheckUserInterrupt();
    for (int k = i + 1; k < n; k++) {
      const double *a = t + (size_t) i * p, *b = t + (size_t) k * p; double s0 = 0, s1 = 0, s2 = 0, s3 = 0; int j = 0;
      for (; j + 3 < p; j += 4) { double d0 = a[j]-b[j], d1 = a[j+1]-b[j+1], d2 = a[j+2]-b[j+2], d3 = a[j+3]-b[j+3];
        s0 += d0*d0; s1 += d1*d1; s2 += d2*d2; s3 += d3*d3; }
      for (; j < p; j++) { double d = a[j]-b[j]; s0 += d*d; }
      o[(R_xlen_t) n * i - (R_xlen_t) i * (i + 1) / 2 + k - i - 1] = sqrt(s0 + s1 + s2 + s3);
    } }
  UNPROTECT(1); return r;
}
/* SCEVAN's nonLinSmooth (niters 100, alpha 0.5, DeltaT 0.2) on every column */
SEXP fast_smooth(SEXP x) {
  SEXP dm = getAttrib(x, R_DimSymbol); int n = INTEGER(dm)[0], p = INTEGER(dm)[1];
  SEXP r = PROTECT(allocMatrix(REALSXP, n, p)); double *y = (double *) R_alloc(n + 1, sizeof(double)), *t = (double *) R_alloc(n + 1, sizeof(double));
  for (int c = 0; c < p; c++) { R_CheckUserInterrupt(); y[0] = 0; memcpy(y + 1, REAL(x) + (size_t) c * n, n * sizeof(double));
    for (int it = 0; it < 100; it++) {
      for (int i = 0; i < n; i++) t[i] = tanh((y[i+1] - y[i]) / 0.5);
      t[n] = tanh(0.0); y[0] = y[0] + 0.2 * 0.0;
      for (int i = 1; i <= n; i++) y[i] = y[i] + 0.2 * (t[i] - t[i-1]);
    }
    memcpy(REAL(r) + (size_t) c * n, y + 1, n * sizeof(double)); }
  UNPROTECT(1); return r;
}
/* dlm::dlmSmooth for dlmModPoly(order = 1, dV = 0.16, dW = 0.001) (m0 = 0, C0 = 1e7), then centred, on every column */
SEXP fast_dlm(SEXP x) {
  SEXP dm = getAttrib(x, R_DimSymbol); int n = INTEGER(dm)[0], p = INTEGER(dm)[1]; const double V = 0.16, W = 0.001;
  SEXP r = PROTECT(allocMatrix(REALSXP, n, p)); double *m = (double *) R_alloc(n + 1, sizeof(double)), *C = (double *) R_alloc(n + 1, sizeof(double));
  C[0] = 1e7; for (int t = 1; t <= n; t++) { double R = C[t-1] + W; C[t] = R * V / (R + V); }
  for (int c = 0; c < p; c++) { const double *y = REAL(x) + (size_t) c * n; double *s = REAL(r) + (size_t) c * n; m[0] = 0;
    for (int t = 1; t <= n; t++) { double R = C[t-1] + W; m[t] = m[t-1] + R / (R + V) * (y[t-1] - m[t-1]); }
    s[n-1] = m[n]; for (int t = n - 1; t >= 1; t--) s[t-1] = m[t] + C[t] / (C[t] + W) * (s[t] - m[t]);
    long double a = 0; for (int i = 0; i < n; i++) a += s[i]; a /= n; for (int i = 0; i < n; i++) s[i] -= (double) a; }
  UNPROTECT(1); return r;
}
