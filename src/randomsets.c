/* z of many random sets of gene families in the phylogenetic mixed model (see pathways in genescreen.py).
   B: m x m, symmetric; J: n sets of k positions, each in ascending order; c, sd: values per family.
   For each set: A = B[J,J], w = sd[J], y = c[J], L = (I - phi A)^-1; z = w'Ly / sqrt(s2 * w'LAw). Solved by conjugate gradients. */
#include <stdlib.h>
#include <math.h>
static float dot(const float *a, const float *b, int k) { float s = 0; 
#pragma omp simd reduction(+:s)
    for (int i = 0; i < k; i++) s += a[i] * b[i]; return s; }
static void mul(const float *A, const float *x, float *r, int k) { for (int a = 0; a < k; a++) r[a] = dot(A + (long)a * k, x, k); }
static double solve(const float *A, const float *q, const float *w, float phi, int k, float *r, float *d, float *p, long *bad) {   /* adds one to *bad if the squared residual stays above 1e-8 of its start; w' (I - phi A)^-1 q */
    double wx = 0; for (int a = 0; a < k; a++) r[a] = d[a] = q[a];
    double rr = dot(r, r, k), r0 = rr; if (r0 == 0) return 0;
    for (int it = 0; it < 200; it++) {
        mul(A, d, p, k); for (int a = 0; a < k; a++) p[a] = d[a] - phi * p[a];
        double s = rr / dot(d, p, k), nn; float sf = s; wx += s * dot(w, d, k);
        for (int a = 0; a < k; a++) r[a] -= sf * p[a];
        nn = dot(r, r, k); if (nn <= 1e-12 * r0) break;
        float t = nn / rr; for (int a = 0; a < k; a++) d[a] = r[a] + t * d[a];
        rr = nn;
    }
    for (int a = 0; a < k; a++) p[a] = r[a];
    if (!(dot(p, p, k) <= 1e-8 * r0)) ++*bad;
    return wx;
}
long random_z(const float *B, long m, const int *J, long n, int k, const float *c, const float *sd, float phi, double s2, double *z) {
    float *A = malloc(sizeof(float) * k * k), *v = malloc(sizeof(float) * k * 6), *w = v, *y = v + k, *q = v + 2 * k;
    long bad = 0;
    for (long s = 0; s < n; s++) {
        const int *j = J + s * k;
        for (int a = 0; a < k; a++) { const float *row = B + (long)j[a] * m; w[a] = sd[j[a]]; y[a] = c[j[a]];
            if (a + 1 < k) for (int b = a + 1; b < k; b++) __builtin_prefetch(B + (long)j[a + 1] * m + j[b]);
            for (int b = a; b < k; b++) A[(long)a * k + b] = row[j[b]]; }
        for (int a = 0; a < k; a++) for (int b = 0; b < a; b++) A[(long)a * k + b] = A[(long)b * k + a];
        mul(A, w, q, k); double g = solve(A, q, w, phi, k, v + 3 * k, v + 4 * k, v + 5 * k, &bad), h = solve(A, y, w, phi, k, v + 3 * k, v + 4 * k, v + 5 * k, &bad);
        z[s] = h / sqrt(s2 * g);
    }
    free(A); free(v); return bad;   /* number of systems that did not converge */
}
