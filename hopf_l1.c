/*
 *  hopf_l1.c      First Lyapunov coefficient at a Hopf point of  x' = f(x)
 *
 *  Yu. A. Kuznetsov, Elements of Applied Bifurcation Theory, 3rd edn, Springer 2004, Sec. 5.4 (the projection formula):
 *
 *     l1 = Re[ <p,C(q,q,qbar)> - 2<p,B(q,A^-1 B(q,qbar))> + <p,B(qbar,(2i w I - A)^-1 B(q,q))> ] / (2 w)
 *
 *  with  A q = i w q,  A^T p = -i w p,  <p,q> = 1.  A is the Jacobian at the equilibrium x and B, C are the
 *  second and third derivatives of f, here from central differences of the vector field along the directions
 *  in question. l1 < 0: the Hopf bifurcation is supercritical (a stable cycle is born); l1 > 0: subcritical.
 *
 *  Nothing here knows about AUTO's data structures. hopf_l1() takes the equilibrium and uses the right-hand side
 *  rhs() with the parameters as they are now. hopf_l1_par() is for use from the AUTO diagram code: it first puts
 *  AUTO's parameter vector into XPP's parameters (as func() in autpp.c does) and puts them back afterwards.
 *
 *  Only for ordinary differential equations (not maps) with n = NODE equations.
 */

#include <stdio.h>
extern int DelayFlag;
#include <stdlib.h>
#include <string.h>
#include <math.h>

int plintf(char *fmt, ...);
extern int (*rhs)();
extern int NODE, NAutoPar, Auto_index_to_array[8];
extern double constants[];
void eigen(int n, double *a, double *ev, double *work, int *ierr);
void evaluate_derived(void);
void redo_all_fun_tables(void);

/* solve M x = b for an m x m matrix M (row-major, overwritten); b is overwritten by x. 1 = ok */
static int hl_solve(int m, double *M, double *b)
{
  int i, j, k, p;
  double big, t;
  for (k = 0; k < m; k++) {
    p = k; big = fabs(M[k * m + k]);
    for (i = k + 1; i < m; i++) if (fabs(M[i * m + k]) > big) { big = fabs(M[i * m + k]); p = i; }
    if (!(big > 1.e-300)) return 0;
    if (p != k) {
      for (j = 0; j < m; j++) { t = M[k * m + j]; M[k * m + j] = M[p * m + j]; M[p * m + j] = t; }
      t = b[k]; b[k] = b[p]; b[p] = t;
    }
    for (i = k + 1; i < m; i++) {
      t = M[i * m + k] / M[k * m + k];
      if (t == 0.0) continue;
      for (j = k; j < m; j++) M[i * m + j] -= t * M[k * m + j];
      b[i] -= t * b[k];
    }
  }
  for (i = m - 1; i >= 0; i--) {
    t = b[i];
    for (j = i + 1; j < m; j++) t -= M[i * m + j] * b[j];
    b[i] = t / M[i * m + i];
  }
  return 1;
}

/* solve (Br + i Bi)(wr + i wi) = (br + i bi) for n x n real Br, Bi (row-major). 1 = ok */
static int hl_csolve(int n, const double *Br, const double *Bi, const double *br, const double *bi,
                     double *wr, double *wi)
{
  int i, j, m = 2 * n, ok;
  double *M = (double *)malloc(sizeof(double) * (size_t)m * (size_t)m), *b = (double *)malloc(sizeof(double) * (size_t)m);
  if (!M || !b) { free(M); free(b); return 0; }
  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++) {
      M[i * m + j] = Br[i * n + j];           M[i * m + n + j] = -Bi[i * n + j];
      M[(n + i) * m + j] = Bi[i * n + j];     M[(n + i) * m + n + j] = Br[i * n + j];
    }
  for (i = 0; i < n; i++) { b[i] = br[i]; b[n + i] = bi[i]; }
  ok = hl_solve(m, M, b);
  if (ok) for (i = 0; i < n; i++) { wr[i] = b[i]; wi[i] = b[n + i]; }
  free(M); free(b);
  return ok;
}

/* an eigenvector of B for the eigenvalue near i*sig, by inverse iteration. 1 = ok */
static int hl_nullv(int n, const double *B, double sig, double *vr, double *vi)
{
  int i, j, it;
  double d = 1.e-9 * (1.0 + fabs(sig)), s;
  double *Br = (double *)malloc(sizeof(double) * (size_t)n * (size_t)n), *Bi = (double *)malloc(sizeof(double) * (size_t)n * (size_t)n);
  double *wr = (double *)malloc(sizeof(double) * (size_t)n), *wi = (double *)malloc(sizeof(double) * (size_t)n);
  int ok = 1;
  if (!Br || !Bi || !wr || !wi) { free(Br); free(Bi); free(wr); free(wi); return 0; }
  for (i = 0; i < n; i++)
    for (j = 0; j < n; j++) { Br[i * n + j] = B[i * n + j] - (i == j ? d : 0.0); Bi[i * n + j] = (i == j ? -sig : 0.0); }
  for (i = 0; i < n; i++) { vr[i] = 1.0 / sqrt((double)n); vi[i] = 0.0; }
  for (it = 0; it < 4 && ok; it++) {
    if (!hl_csolve(n, Br, Bi, vr, vi, wr, wi)) { ok = 0; break; }
    s = 0.0;
    for (i = 0; i < n; i++) s += wr[i] * wr[i] + wi[i] * wi[i];
    s = sqrt(s);
    if (!(s > 0.0)) { ok = 0; break; }
    for (i = 0; i < n; i++) { vr[i] = wr[i] / s; vi[i] = wi[i] / s; }
  }
  free(Br); free(Bi); free(wr); free(wi);
  return ok;
}

typedef struct { int n; double h; const double *x; double *xs, *f; } HLW;

static void hl_f(HLW *w, const double *dir1, double c1, const double *dir2, double c2, const double *dir3, double c3,
                 double *out)
{
  int k;
  for (k = 0; k < w->n; k++)
    w->xs[k] = w->x[k] + w->h * (c1 * dir1[k] + (dir2 ? c2 * dir2[k] : 0.0) + (dir3 ? c3 * dir3[k] : 0.0));
  (*rhs)(0.0, w->xs, out, w->n);
}

/* B(u,v) and C(u,v,w) for real vectors, by central differences of f */
static void hl_Bre(HLW *w, const double *u, const double *v, double *out)
{
  static const int c[4][3] = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
  int q, k;
  for (k = 0; k < w->n; k++) out[k] = 0.0;
  for (q = 0; q < 4; q++) {
    hl_f(w, u, c[q][0], v, c[q][1], NULL, 0.0, w->f);
    for (k = 0; k < w->n; k++) out[k] += c[q][2] * w->f[k];
  }
  for (k = 0; k < w->n; k++) out[k] /= 4.0 * w->h * w->h;
}

static void hl_Cre(HLW *w, const double *u, const double *v, const double *z, double *out)
{
  int a, b, c, k;
  for (k = 0; k < w->n; k++) out[k] = 0.0;
  for (a = -1; a <= 1; a += 2) for (b = -1; b <= 1; b += 2) for (c = -1; c <= 1; c += 2) {
    hl_f(w, u, a, v, b, z, c, w->f);
    for (k = 0; k < w->n; k++) out[k] += a * b * c * w->f[k];
  }
  for (k = 0; k < w->n; k++) out[k] /= 8.0 * w->h * w->h * w->h;
}

static int hl_zero(int n, const double *v) { int k; for (k = 0; k < n; k++) if (v[k] != 0.0) return 0; return 1; }

/* complex bilinear form B(U,V), U = Ur + i Ui, ... */
static void hl_Bc(HLW *w, const double *Ur, const double *Ui, const double *Vr, const double *Vi, double *Or, double *Oi)
{
  int k, n = w->n;
  double *t = (double *)malloc(sizeof(double) * (size_t)n);
  for (k = 0; k < n; k++) { Or[k] = 0.0; Oi[k] = 0.0; }
  hl_Bre(w, Ur, Vr, t); for (k = 0; k < n; k++) Or[k] += t[k];
  hl_Bre(w, Ui, Vi, t); for (k = 0; k < n; k++) Or[k] -= t[k];
  hl_Bre(w, Ur, Vi, t); for (k = 0; k < n; k++) Oi[k] += t[k];
  hl_Bre(w, Ui, Vr, t); for (k = 0; k < n; k++) Oi[k] += t[k];
  free(t);
}

/* complex trilinear form C(U,V,W) */
static void hl_Cc(HLW *w, const double *Ur, const double *Ui, const double *Vr, const double *Vi,
                  const double *Wr, const double *Wi, double *Or, double *Oi)
{
  static const double ip[4][2] = {{1, 0}, {0, 1}, {-1, 0}, {0, -1}};
  int m, k, n = w->n;
  double *t = (double *)malloc(sizeof(double) * (size_t)n);
  for (k = 0; k < n; k++) { Or[k] = 0.0; Oi[k] = 0.0; }
  for (m = 0; m < 8; m++) {
    int a = m & 1, b = (m >> 1) & 1, c = (m >> 2) & 1;
    const double *u = a ? Ui : Ur, *v = b ? Vi : Vr, *z = c ? Wi : Wr;
    if (hl_zero(n, u) || hl_zero(n, v) || hl_zero(n, z)) continue;
    hl_Cre(w, u, v, z, t);
    for (k = 0; k < n; k++) { Or[k] += ip[a + b + c][0] * t[k]; Oi[k] += ip[a + b + c][1] * t[k]; }
  }
  free(t);
}

/* x: the equilibrium (n values). The parameters are those now in force. Returns 1 and sets *l1 (and *omega, the
   Hopf frequency) if x has a pair of eigenvalues +-i*omega near the imaginary axis; 0 if not or if anything fails. */
int hopf_l1x(int n, const double *x, double *l1, double *omega, double *scale)
{
  int i, j, ier = 0, ok = 0, k;
  /* storage: 5 matrices of n*n (A, AT, column-major copy, Br, Bi) and about 30 vectors of n */
  double *A = NULL, *AT = NULL, *cm = NULL, *ev = NULL, *work = NULL, *buf = NULL;
  double *qr, *qi, *p0r, *p0i, *pr, *pi, *qbi, *g11r, *g11i, *g20r, *g20i, *a11, *h20r, *h20i;
  double *c3r, *c3i, *t2r, *t2i, *t3r, *t3i, *zero, *Br, *Bi;
  double om = 0.0, best = 1.e300, big = 0.0, sr, si, s2, re, h;
  HLW w;
  if (n < 2) return 0;

  /* all the work arrays in one block */
  buf = (double *)calloc((size_t)(5 * n * n + 40 * n + 8), sizeof(double));
  if (!buf) return 0;
  A = buf; AT = A + n * n; cm = AT + n * n; Br = cm + n * n; Bi = Br + n * n;
  ev = Bi + n * n; work = ev + 2 * n;
  qr = work + n; qi = qr + n; p0r = qi + n; p0i = p0r + n; pr = p0i + n; pi = pr + n; qbi = pi + n;
  g11r = qbi + n; g11i = g11r + n; g20r = g11i + n; g20i = g20r + n; a11 = g20i + n; h20r = a11 + n; h20i = h20r + n;
  c3r = h20i + n; c3i = c3r + n; t2r = c3i + n; t2i = t2r + n; t3r = t2i + n; t3i = t3r + n; zero = t3i + n;

  for (k = 0; k < n; k++) if (fabs(x[k]) > big) big = fabs(x[k]);
  h = 1.e-3 * (1.0 + big);
  {
    double *xs = (double *)malloc(sizeof(double) * (size_t)n), *f = (double *)malloc(sizeof(double) * (size_t)n);
    double *f1 = (double *)malloc(sizeof(double) * (size_t)n), *f2 = (double *)malloc(sizeof(double) * (size_t)n);
    if (!xs || !f || !f1 || !f2) { free(xs); free(f); free(f1); free(f2); free(buf); return 0; }
    w.n = n; w.h = h; w.x = x; w.xs = xs; w.f = f;

    /* Jacobian A by central differences */
    for (j = 0; j < n; j++) {
      double d = 1.e-6 * (1.0 + fabs(x[j]));
      for (k = 0; k < n; k++) xs[k] = x[k];
      xs[j] = x[j] + d; (*rhs)(0.0, xs, f1, n);
      xs[j] = x[j] - d; (*rhs)(0.0, xs, f2, n);
      for (i = 0; i < n; i++) A[i * n + j] = (f1[i] - f2[i]) / (2.0 * d);
    }
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) AT[i * n + j] = A[j * n + i];

    /* eigenvalues of A (XPP's own routine wants a column-major copy) */
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) cm[i + j * n] = A[i * n + j];
    eigen(n, cm, ev, work, &ier);
    if (ier != 0) goto done;
    for (i = 0; i < n; i++) {
      double re_ = ev[2 * i], im_ = ev[2 * i + 1];
      if (im_ > 1.e-8 * (1.0 + big) && fabs(re_) < best) { best = fabs(re_); om = im_; }
    }
    if (!(om > 0.0)) goto done;
    *omega = om;
    if (scale) { *scale = 0.0; for (i = 0; i < n; i++) { double m_ = hypot(ev[2 * i], ev[2 * i + 1]); if (m_ > *scale) *scale = m_; } }

    /* eigenvectors q (A q = i om q) and p (A^T p = -i om p), with <p,q> = conj(p).q = 1 */
    if (!hl_nullv(n, A, om, qr, qi) || !hl_nullv(n, AT, -om, p0r, p0i)) goto done;
    sr = 0.0; si = 0.0;
    for (k = 0; k < n; k++) { sr += p0r[k] * qr[k] + p0i[k] * qi[k]; si += p0r[k] * qi[k] - p0i[k] * qr[k]; }
    s2 = sr * sr + si * si;
    if (!(s2 > 0.0)) goto done;
    for (k = 0; k < n; k++) { pr[k] = (p0r[k] * sr - p0i[k] * si) / s2; pi[k] = (p0r[k] * si + p0i[k] * sr) / s2; }
    for (k = 0; k < n; k++) { qbi[k] = -qi[k]; zero[k] = 0.0; }

    /* g11 = B(q,qbar), a11 = A^-1 g11 */
    hl_Bc(&w, qr, qi, qr, qbi, g11r, g11i);
    for (k = 0; k < n; k++) a11[k] = g11r[k];
    { double *M = (double *)malloc(sizeof(double) * (size_t)n * (size_t)n);
      if (!M) goto done;
      memcpy(M, A, sizeof(double) * (size_t)n * (size_t)n);
      if (!hl_solve(n, M, a11)) { free(M); goto done; }
      free(M); }
    /* g20 = B(q,q), h20 = (2 i om I - A)^-1 g20 */
    hl_Bc(&w, qr, qi, qr, qi, g20r, g20i);
    for (i = 0; i < n; i++) for (j = 0; j < n; j++) { Br[i * n + j] = -A[i * n + j]; Bi[i * n + j] = (i == j ? 2.0 * om : 0.0); }
    if (!hl_csolve(n, Br, Bi, g20r, g20i, h20r, h20i)) goto done;
    /* the three terms */
    hl_Cc(&w, qr, qi, qr, qi, qr, qbi, c3r, c3i);
    hl_Bc(&w, qr, qi, a11, zero, t2r, t2i);
    hl_Bc(&w, qr, qbi, h20r, h20i, t3r, t3i);
    re = 0.0;
    for (k = 0; k < n; k++) {
      double vr = c3r[k] - 2.0 * t2r[k] + t3r[k], vi = c3i[k] - 2.0 * t2i[k] + t3i[k];
      re += pr[k] * vr + pi[k] * vi;
    }
    *l1 = re / (2.0 * om);
    ok = (*l1 == *l1);
  done:
    free(xs); free(f); free(f1); free(f2);
  }
  free(buf);
  return ok;
}

int hopf_l1(int n, const double *x, double *l1, double *omega)
{
  return hopf_l1x(n, x, l1, omega, NULL);
}

/* For the AUTO diagram code: par is AUTO's parameter vector and u the state at the point (first NODE entries).
   The parameters of the model are set from par (as func() in autpp.c does) and restored afterwards, so that the
   parameters you are using are not changed by redrawing a diagram. */
static int hopf_l1x_par(const double *par, const double *u, double *l1, double *omega, double *scale)
{
  int i, ok;
  double saved[8];
  for (i = 0; i < NAutoPar && i < 8; i++) { saved[i] = constants[Auto_index_to_array[i]]; constants[Auto_index_to_array[i]] = par[i]; }
  evaluate_derived();
  redo_all_fun_tables();
  ok = hopf_l1x(NODE, u, l1, omega, scale);
  for (i = 0; i < NAutoPar && i < 8; i++) constants[Auto_index_to_array[i]] = saved[i];
  evaluate_derived();
  redo_all_fun_tables();
  return ok;
}

int hopf_l1_par(const double *par, const double *u, double *l1, double *omega)
{
  double sc;
  return hopf_l1x_par(par, u, l1, omega, &sc);
}

/* ------------------------------------------------------------------------------------------------------------
   For the drawing of two-parameter Hopf curves in the AUTO window.

   The points of a curve arrive one at a time (and again, in order, whenever the diagram is redrawn). For each one
   the first Lyapunov coefficient is found (and remembered, so that redrawing is quick) and then:
     * hopf_curve_point() gives its sign, for the colour of the curve, and tells when l1 has changed sign since the
       previous point of the same curve: a generalised Hopf (Bautin, GH) point, where the position is found by
       interpolating l1 linearly between the two points (frac is the fraction of the way from the previous point).
     * a point counts only if there is a genuine pair of eigenvalues +-i*omega and omega is not tiny compared with
       the other eigenvalues. That keeps neutral saddles, and the neighbourhood of a Bogdanov-Takens or zero-Hopf
       point (where omega goes to 0 and l1 can change sign by going through infinity), from being called GH.
   ------------------------------------------------------------------------------------------------------------ */

typedef struct hlent { double p1, p2, l1, om, sc; int icp1, icp2, ok; struct hlent *next; } HLENT;
#define HL_TAB 2048
static HLENT *hl_tab[HL_TAB];

static unsigned hl_hash(double a, double b)
{
  unsigned long long x, y;
  memcpy(&x, &a, sizeof x); memcpy(&y, &b, sizeof y);
  x ^= y * 0x9E3779B97F4A7C15ULL; x ^= x >> 29; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 32;
  return (unsigned)(x % HL_TAB);
}

/* forget the remembered values (for a new model, or if parameters that AUTO does not hold have been changed) */
static void c2_cache_clear(void);
void hopf_l1_cache_clear(void)
{
  int i;
  c2_cache_clear();
  for (i = 0; i < HL_TAB; i++) {
    HLENT *e = hl_tab[i], *nx;
    while (e) { nx = e->next; free(e); e = nx; }
    hl_tab[i] = NULL;
  }
}

static HLENT *hl_find(const double *par, const double *u, int icp1, int icp2)
{
  double p1 = par[icp1], p2 = par[icp2];
  unsigned h = hl_hash(p1, p2);
  HLENT *e;
  for (e = hl_tab[h]; e; e = e->next)
    if (e->p1 == p1 && e->p2 == p2 && e->icp1 == icp1 && e->icp2 == icp2) return e;
  e = (HLENT *)calloc(1, sizeof(HLENT));
  if (!e) return NULL;
  e->p1 = p1; e->p2 = p2; e->icp1 = icp1; e->icp2 = icp2;
  e->ok = hopf_l1x_par(par, u, &e->l1, &e->om, &e->sc);
  e->next = hl_tab[h]; hl_tab[h] = e;
  return e;
}

static int hl_good(const HLENT *e) { return e && e->ok && e->om > 1.e-2 * e->sc; }

static int hl_have = 0;
static double hl_lprev = 0.0, hl_p1prev = 0.0, hl_p2prev = 0.0;
static double hl_printed[40][2];
static int hl_nprinted = 0;

/* first = 1 for the first point of a curve. Returns 1 if l1 changed sign between the previous point and this one. */
extern int DelayFlag;
int hopf_curve_point(int first, const double *par, const double *u, int icp1, int icp2,
                     const char *name1, const char *name2, int *sign, double *frac)
{
  HLENT *e;
  int gh = 0, i;
  *sign = 0; *frac = 0.0;
  /* the first Lyapunov coefficient is computed from the ODE right-hand side
     (Taylor coefficients, no delayed arguments): it is not valid for DDEs */
  if (DelayFlag) { hl_have = 0; return 0; }
  e = hl_find(par, u, icp1, icp2);
  if (first) hl_have = 0;
  if (hl_good(e)) {
    *sign = e->l1 > 0.0 ? 1 : -1;
    if (hl_have && hl_lprev * e->l1 < 0.0) {
      double f = hl_lprev / (hl_lprev - e->l1), g1 = hl_p1prev + f * (e->p1 - hl_p1prev), g2 = hl_p2prev + f * (e->p2 - hl_p2prev);
      gh = 1; *frac = f;
      (void)g1; (void)g2; (void)i; (void)name1; (void)name2;
    }
    hl_have = 1; hl_lprev = e->l1; hl_p1prev = e->p1; hl_p2prev = e->p2;
  } else hl_have = 0;
  return gh;
}

/* just the sign of l1 at a point of a Hopf curve (for the PostScript drawing): -1, +1, or 0 if there is none */
int hopf_curve_sign(const double *par, const double *u, int icp1, int icp2)
{
  HLENT *e;
  if (DelayFlag) return 0;
  e = hl_find(par, u, icp1, icp2);
  if (!hl_good(e)) return 0;
  return e->l1 > 0.0 ? 1 : -1;
}

/* ============================================================================================================
   Codimension-two points on two-parameter curves of equilibria.  (See codim2.h.)

   At every point of a fold (LP) or Hopf (HB) curve some test functions are computed.  A codim-2 point is
   where one of them changes sign between two consecutive points of the curve; its position is found by
   interpolating linearly.

     fold curve  (one eigenvalue is 0; p and q are unit left and right null vectors)
        BT   <p,q>  changes sign: the null vector has become a generalised eigenvector (a double zero eigenvalue)
        CP   <p,B(q,q)>  changes sign: the quadratic coefficient of the fold vanishes (cusp)
        ZH   the real part of the complex pair nearest the imaginary axis changes sign  (zero + i w)
     Hopf curve  (eigenvalues +-i w)
        BT   the product of the Hopf pair (= w^2) changes sign: it turns into a neutral saddle
        ZH   the real eigenvalue nearest 0 changes sign                           (i w + zero)
        HH   another complex pair crosses the imaginary axis                      (i w1 + i w2)
        GH   the first Lyapunov coefficient changes sign                          (Bautin)

   p and q are only defined up to sign, so each is oriented to agree with its value at the previous point of
   the curve.  (Dividing the cusp coefficient by <p,q>, as is often done, makes it blow up at a BT point, which
   would then be mistaken for a cusp; <p,B(q,q)> stays finite.)  Only for ordinary differential equations.
   ============================================================================================================ */

#include "codim2.h"

char *c2_names[C2_NALL] = { "BT", "CP", "ZH", "HH", "GH", "SNIC", "HOM?" };

#define C2_NT C2_NTYPES

typedef struct { int tok[C2_NT]; double t[C2_NT]; double scale; int vok; double *q, *p; } C2VAL;

static int c2_valid(int kind, int k)
{
  if (kind == C2_LP) return k == C2_BT || k == C2_ZH || k == C2_CP;
  return k == C2_BT || k == C2_ZH || k == C2_HH || k == C2_GH;
}

/* x: the equilibrium, kind: C2_LP or C2_HB; the parameters are those now in force. v->q and v->p must have room for
   n values.  1 if the eigenvalues could be found.  For a fold, the values stored for BT and CP are as computed with
   the p and q found here (unoriented). */
static int c2_eval(int kind, int n, const double *x, C2VAL *v)
{
  int i, j, k, ier = 0, ok = 0;
  double *buf = (double *)calloc((size_t)(3 * n * n + 12 * n + 8), sizeof(double));
  double *A, *AT, *cm, *ev, *work, *xs, *f1, *f2, *qr, *qi, *pr, *pi, *Bq;
  double big = 0.0, sc = 0.0, tolim, best;
  for (k = 0; k < C2_NT; k++) { v->tok[k] = 0; v->t[k] = 0.0; }
  v->vok = 0; v->scale = 0.0;
  if (!buf) return 0;
  A = buf; AT = A + n * n; cm = AT + n * n; ev = cm + n * n; work = ev + 2 * n;
  xs = work + n; f1 = xs + n; f2 = f1 + n; qr = f2 + n; qi = qr + n; pr = qi + n; pi = pr + n; Bq = pi + n;

  for (k = 0; k < n; k++) if (fabs(x[k]) > big) big = fabs(x[k]);
  for (j = 0; j < n; j++) {                       /* Jacobian by central differences */
    double d = 1.e-6 * (1.0 + fabs(x[j]));
    for (k = 0; k < n; k++) xs[k] = x[k];
    xs[j] = x[j] + d; (*rhs)(0.0, xs, f1, n);
    xs[j] = x[j] - d; (*rhs)(0.0, xs, f2, n);
    for (i = 0; i < n; i++) A[i * n + j] = (f1[i] - f2[i]) / (2.0 * d);
  }
  for (i = 0; i < n; i++) for (j = 0; j < n; j++) { AT[i * n + j] = A[j * n + i]; cm[i + j * n] = A[i * n + j]; }
  eigen(n, cm, ev, work, &ier);
  if (ier != 0) goto done;
  for (i = 0; i < n; i++) { double m = hypot(ev[2 * i], ev[2 * i + 1]); if (m > sc) sc = m; }
  v->scale = sc;
  tolim = 1.e-9 * (1.0 + sc);

  if (kind == C2_LP) {
    int i0 = 0, j1 = -1;
    best = 1.e300;
    for (i = 0; i < n; i++) { double m = hypot(ev[2 * i], ev[2 * i + 1]); if (m < best) { best = m; i0 = i; } }
    /* ZH: the complex pair nearest the imaginary axis */
    best = 1.e300; j1 = -1;
    for (i = 0; i < n; i++) if (i != i0 && ev[2 * i + 1] > tolim && fabs(ev[2 * i]) < best) { best = fabs(ev[2 * i]); j1 = i; }
    if (j1 >= 0) { v->tok[C2_ZH] = 1; v->t[C2_ZH] = ev[2 * j1]; }
    /* BT and CP from the null vectors */
    if (hl_nullv(n, A, 0.0, qr, qi) && hl_nullv(n, AT, 0.0, pr, pi)) {
      double nq = 0.0, np = 0.0, s = 0.0, c = 0.0, h = 1.e-3 * (1.0 + big);
      HLW w;
      for (k = 0; k < n; k++) { nq += qr[k] * qr[k]; np += pr[k] * pr[k]; }
      nq = sqrt(nq); np = sqrt(np);
      if (nq > 0.0 && np > 0.0) {
        for (k = 0; k < n; k++) { qr[k] /= nq; pr[k] /= np; s += pr[k] * qr[k]; }
        w.n = n; w.h = h; w.x = x; w.xs = xs; w.f = f1;
        hl_Bre(&w, qr, qr, Bq);
        for (k = 0; k < n; k++) c += pr[k] * Bq[k];
        if (c == c && s == s) {
          v->tok[C2_BT] = 1; v->t[C2_BT] = s;
          v->tok[C2_CP] = 1; v->t[C2_CP] = c;
          if (v->q && v->p) { v->vok = 1; for (k = 0; k < n; k++) { v->q[k] = qr[k]; v->p[k] = pr[k]; } }
        }
      }
    }
    ok = 1;
  } else {
    int pi_ = -1, pj_ = -1, jr = -1, jc = -1;
    best = 1.e300;
    for (i = 0; i < n; i++) for (j = i + 1; j < n; j++) {
      double m = hypot(ev[2 * i] + ev[2 * j], ev[2 * i + 1] + ev[2 * j + 1]);
      if (m < best) { best = m; pi_ = i; pj_ = j; }
    }
    if (pi_ < 0 || best > 0.05 * sc) goto done;     /* no pair +-i w: not a point of a Hopf curve */
    /* BT: the product of the pair is w^2, positive for a Hopf point and negative for a neutral saddle */
    v->tok[C2_BT] = 1;
    v->t[C2_BT] = ev[2 * pi_] * ev[2 * pj_] - ev[2 * pi_ + 1] * ev[2 * pj_ + 1];
    /* ZH: the real eigenvalue nearest 0 */
    best = 1.e300;
    for (i = 0; i < n; i++) if (i != pi_ && i != pj_ && fabs(ev[2 * i + 1]) < tolim && fabs(ev[2 * i]) < best) { best = fabs(ev[2 * i]); jr = i; }
    if (jr >= 0) { v->tok[C2_ZH] = 1; v->t[C2_ZH] = ev[2 * jr]; }
    /* HH: another complex pair nearest the imaginary axis */
    best = 1.e300;
    for (i = 0; i < n; i++) if (i != pi_ && i != pj_ && ev[2 * i + 1] > tolim && fabs(ev[2 * i]) < best) { best = fabs(ev[2 * i]); jc = i; }
    if (jc >= 0) { v->tok[C2_HH] = 1; v->t[C2_HH] = ev[2 * jc]; }
    /* GH: the first Lyapunov coefficient (only where there is a genuine pair with w not tiny) */
    { double l1, om, sc2;
      if (hopf_l1x(n, x, &l1, &om, &sc2) && om > 1.e-2 * sc2) { v->tok[C2_GH] = 1; v->t[C2_GH] = l1; } }
    ok = 1;
  }
done:
  free(buf);
  return ok;
}

typedef struct c2ent { int kind, icp1, icp2, n, ok; double p1, p2; C2VAL v; struct c2ent *next; } C2ENT;
#define C2_TAB 2048
static C2ENT *c2_tab[C2_TAB];

static void c2_cache_clear(void)
{
  int i;
  for (i = 0; i < C2_TAB; i++) {
    C2ENT *e = c2_tab[i], *nx;
    while (e) { nx = e->next; free(e->v.q); free(e->v.p); free(e); e = nx; }
    c2_tab[i] = NULL;
  }
}

static C2ENT *c2_find(int kind, const double *par, const double *u, int icp1, int icp2)
{
  double p1 = par[icp1], p2 = par[icp2];
  unsigned h = hl_hash(p1, p2) % C2_TAB;
  C2ENT *e;
  int i, n = NODE;
  double saved[8];
  for (e = c2_tab[h]; e; e = e->next)
    if (e->kind == kind && e->icp1 == icp1 && e->icp2 == icp2 && e->p1 == p1 && e->p2 == p2 && e->n == n) return e;
  e = (C2ENT *)calloc(1, sizeof(C2ENT));
  if (!e) return NULL;
  e->kind = kind; e->icp1 = icp1; e->icp2 = icp2; e->p1 = p1; e->p2 = p2; e->n = n;
  e->v.q = (double *)calloc((size_t)n, sizeof(double));
  e->v.p = (double *)calloc((size_t)n, sizeof(double));
  /* the model's parameters are set from AUTO's for the moment, as in hopf_l1x_par() */
  for (i = 0; i < NAutoPar && i < 8; i++) { saved[i] = constants[Auto_index_to_array[i]]; constants[Auto_index_to_array[i]] = par[i]; }
  evaluate_derived();
  redo_all_fun_tables();
  e->ok = c2_eval(kind, n, u, &e->v);
  for (i = 0; i < NAutoPar && i < 8; i++) constants[Auto_index_to_array[i]] = saved[i];
  evaluate_derived();
  redo_all_fun_tables();
  e->next = c2_tab[h]; c2_tab[h] = e;
  return e;
}

/* what the previous point of the curve looked like */
static int sp_have = 0, sp_kind = -1, sp_n = 0;
static double sp_par[8];
static double *sp_u = NULL, *sp_q = NULL, *sp_p = NULL, *ev_u = NULL;
static C2VAL sp_v;

static int c2_ensure(int n)
{
  if (n == sp_n && sp_u) return 1;
  free(sp_u); free(sp_q); free(sp_p); free(ev_u);
  sp_u = (double *)calloc((size_t)n, sizeof(double));
  sp_q = (double *)calloc((size_t)n, sizeof(double));
  sp_p = (double *)calloc((size_t)n, sizeof(double));
  ev_u = (double *)calloc((size_t)n * C2_MAXEV, sizeof(double));
  sp_n = n; sp_have = 0; sp_v.q = sp_q; sp_v.p = sp_p;
  return sp_u && sp_q && sp_p && ev_u;
}

static int c2_curve_id = 0;
void codim2_stream_reset(void) { sp_have = 0; }

int codim2_stream(int kind, int first, const double *par, const double *u, int icp1, int icp2, C2EVENT *ev)
{
  C2ENT *e;
  int nev = 0, k, i, n = NODE;
  C2VAL cur;
  double *qc, *pc, sq = 1.0, sp = 1.0;
  if (DelayFlag || n < 2 || !c2_ensure(n)) { sp_have = 0; return 0; }
  e = c2_find(kind, par, u, icp1, icp2);
  if (first || kind != sp_kind) { sp_have = 0; c2_curve_id++; }
  if (!e || !e->ok) { sp_have = 0; return 0; }
  sp_kind = kind;
  cur = e->v;
  qc = (double *)malloc(sizeof(double) * (size_t)n * 2);
  if (!qc) { sp_have = 0; return 0; }
  pc = qc + n;
  if (cur.vok) {
    double dq = 0.0, dp = 0.0;
    for (k = 0; k < n; k++) { qc[k] = cur.q[k]; pc[k] = cur.p[k]; }
    if (sp_have && sp_v.vok) {
      for (k = 0; k < n; k++) { dq += qc[k] * sp_q[k]; dp += pc[k] * sp_p[k]; }
      if (dq < 0.0) sq = -1.0;
      if (dp < 0.0) sp = -1.0;
    }
    for (k = 0; k < n; k++) { qc[k] *= sq; pc[k] *= sp; }
    cur.t[C2_BT] *= sq * sp;   /* <p,q> flips with either */
    cur.t[C2_CP] *= sp;        /* <p,B(q,q)> flips only with p */
  }
  if (sp_have) {
    for (k = 0; k < C2_NT; k++) {
      double t0, t1, lim, f;
      if (!c2_valid(kind, k) || !sp_v.tok[k] || !cur.tok[k]) continue;
      t0 = sp_v.t[k]; t1 = cur.t[k];
      if (!(t0 * t1 < 0.0)) continue;
      /* For the tests that follow one eigenvalue (and so can be fooled when two eigenvalues change places), both
         values must be small compared with the spectrum.  The others are not about a choice of eigenvalue. */
      if (k == C2_ZH || k == C2_HH) lim = 0.3 * (sp_v.scale > cur.scale ? sp_v.scale : cur.scale);
      else lim = 1.e300;
      if (fabs(t0) > lim || fabs(t1) > lim) continue;
      if (nev >= C2_MAXEV) break;
      f = t0 / (t0 - t1);
      ev[nev].type = k;
      ev[nev].kind = kind;
      ev[nev].curve = c2_curve_id;
      ev[nev].frac = f;
      for (i = 0; i < 8; i++) ev[nev].par[i] = sp_par[i] + f * (par[i] - sp_par[i]);
      ev[nev].u = ev_u + (size_t)nev * n;
      for (i = 0; i < n; i++) ev[nev].u[i] = sp_u[i] + f * (u[i] - sp_u[i]);
      nev++;
    }
  }
  /* remember this point */
  sp_v = cur; sp_v.q = sp_q; sp_v.p = sp_p;
  for (k = 0; k < n; k++) { sp_u[k] = u[k]; if (cur.vok) { sp_q[k] = qc[k]; sp_p[k] = pc[k]; } }
  for (i = 0; i < 8; i++) sp_par[i] = par[i];
  sp_have = 1;
  free(qc);
  return nev;
}

/* ============================================================================================================
   The eigenvalues of the Jacobian at a point of a curve, as a short string for the table of codim-2 points:
   the (up to) three of smallest modulus, which are the ones that matter at a fold, Hopf or higher
   codimension point.  Complex pairs are shown once.  The model's parameters are set from AUTO's for the
   moment, as in c2_find().
   ============================================================================================================ */
void codim2_eigs(const double *par, const double *u, char *out, int len)
{
  int n = NODE, i, j, k, ier = 0, ns = 0, nshow;
  double saved[8];
  double *buf, *A, *cm, *ev, *work, *xs, *f1, *f2, *re, *im, *mag;
  int *idx;
  char tmp[64];
  out[0] = '\0';
  if (DelayFlag || n < 1) return;
  buf = (double *)calloc((size_t)(2 * n * n + 7 * n + 8), sizeof(double));
  idx = (int *)calloc((size_t)n, sizeof(int));
  if (!buf || !idx) { free(buf); free(idx); return; }
  A = buf; cm = A + n * n; ev = cm + n * n; work = ev + 2 * n; xs = work + n; f1 = xs + n; f2 = f1 + n;
  re = f2 + n; im = re + n; mag = im + n;
  for (i = 0; i < NAutoPar && i < 8; i++) { saved[i] = constants[Auto_index_to_array[i]]; constants[Auto_index_to_array[i]] = par[i]; }
  evaluate_derived();
  redo_all_fun_tables();
  for (j = 0; j < n; j++) {
    double d = 1.e-6 * (1.0 + fabs(u[j]));
    for (k = 0; k < n; k++) xs[k] = u[k];
    xs[j] = u[j] + d; (*rhs)(0.0, xs, f1, n);
    xs[j] = u[j] - d; (*rhs)(0.0, xs, f2, n);
    for (i = 0; i < n; i++) A[i * n + j] = (f1[i] - f2[i]) / (2.0 * d);
  }
  for (i = 0; i < n; i++) for (j = 0; j < n; j++) cm[i + j * n] = A[i * n + j];
  eigen(n, cm, ev, work, &ier);
  for (i = 0; i < NAutoPar && i < 8; i++) constants[Auto_index_to_array[i]] = saved[i];
  evaluate_derived();
  redo_all_fun_tables();
  if (ier == 0) {
    for (i = 0; i < n; i++) {
      if (ev[2 * i + 1] < -1.e-12 * (1.0 + fabs(ev[2 * i]))) continue;   /* the conjugate partner of one already listed */
      re[ns] = ev[2 * i]; im[ns] = ev[2 * i + 1]; mag[ns] = hypot(re[ns], im[ns]); idx[ns] = ns; ns++;
    }
    for (i = 0; i < ns; i++) for (j = i + 1; j < ns; j++)          /* smallest modulus first */
      if (mag[idx[j]] < mag[idx[i]]) { int t = idx[i]; idx[i] = idx[j]; idx[j] = t; }
    nshow = ns < 3 ? ns : 3;
    for (i = 0; i < nshow; i++) {
      k = idx[i];
      if (fabs(im[k]) < 1.e-9 * (1.0 + fabs(re[k]))) sprintf(tmp, "%.3g", re[k]);
      else sprintf(tmp, "%.3g%+.3gi", re[k], im[k]);
      if ((int)(strlen(out) + strlen(tmp) + 2) >= len) break;
      if (out[0]) strcat(out, "  ");
      strcat(out, tmp);
    }
  }
  free(buf); free(idx);
}
