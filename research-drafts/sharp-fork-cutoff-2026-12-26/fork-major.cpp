#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstring>
using namespace std;
using V = double __attribute__((vector_size(64)));
constexpr int N = 14, L = sizeof(V) / sizeof(double), M = 450;
inline V splat(double x) {
  V v;
  for (int i = 0; i < L; i++)
    v[i] = x;
  return v;
}
inline V absval(V x) {
  V v;
  for (int i = 0; i < L; i++)
    v[i] = abs(x[i]);
  return v;
}
inline V load(const double *p) {
  V v;
  memcpy(&v, p, sizeof(V));
  return v;
}
inline double sum(V v) {
  double t = 0;
  for (int i = 0; i < L; i++)
    t += v[i];
  return t;
}
template <class R> struct Linear {
  R v[N], u, r;
};
using A = Linear<double>;
using B = Linear<V>;
template <class R> inline Linear<R> operator+(Linear<R> x, Linear<R> y) {
  for (int i = 0; i < N; i++)
    x.v[i] += y.v[i];
  x.u += y.u;
  x.r += y.r;
  return x;
}
template <class R> inline Linear<R> operator-(Linear<R> x, Linear<R> y) {
  for (int i = 0; i < N; i++)
    x.v[i] -= y.v[i];
  x.u += y.u;
  x.r += y.r;
  return x;
}
template <class R> inline Linear<R> operator*(Linear<R> x, R t) {
  for (int i = 0; i < N; i++)
    x.v[i] *= t;
  x.u *= t;
  x.r *= t;
  return x;
}
inline A neg(A x) {
  for (double &a : x.v)
    a = -a;
  return x;
}
inline B cast(A x) {
  B b;
  for (int i = 0; i < N; i++)
    b.v[i] = splat(x.v[i]);
  b.u = splat(x.u);
  b.r = splat(x.r);
  return b;
}
inline double weight(A x) {
  double t = x.u + x.r;
  for (double a : x.v)
    t += abs(a);
  return t;
}
inline V weight(B x) {
  V a = x.u, b = x.r;
  for (int i = 0; i < N; i += 2) {
    a += absval(x.v[i]);
    b += absval(x.v[i + 1]);
  }
  return a + b;
}
// Signed coefficients in the first N channels. u pays for all other
// retained terms and linear rounding errors, r for omitted channels.
constexpr double pad = 1.0000002, jitter = 1.e-8, dust = 1.e-240;
inline V seal(V x) { return x * pad + dust; }
inline B protect(B b, V scale) {
  b.u = seal(b.u + jitter * scale);
  b.r = seal(b.r);
  return b;
}
inline double total(A a) { return weight(a) * 1.000000001 + dust; }
inline V total(B b) { return weight(b) * 1.000000001 + dust; }
inline void record(V &peak, V ratio) {
  for (int k = 0; k < L; k++)
    if (!(ratio[k] >= 0. && ratio[k] < .65))
      peak[k] = 1.;
  peak = (ratio > peak) ? ratio : peak;
}
// A jet at local frequency, no extra change of frequency left.
struct J {
  V a;
  B b;
  V c, h, l;
};
inline J jexp(V a, A y) {
  double t = total(y);
  V c = a * (.5 * t * t);
  return {a, protect(cast(y) * a, a * t), seal(c), seal(c * t / (3. - t)),
          seal(a * (t * y.r))};
}
inline J add(J x, J y) {
  return {x.a + y.a, protect(x.b + y.b, total(x.b) + total(y.b)),
          seal(x.c + y.c), seal(x.h + y.h), seal(x.l + y.l)};
}
inline J mul(J x, A y, double a) {
  double t = total(y), m = t / (1. - .5 * t);
  V b = total(x.b);
  V c = x.c + (b + .5 * x.a * t) * t;
  V h = x.h + (x.h + x.c) * m + b * m * (.5 * t) +
        x.a * (t * t * t / (6. - 2 * t));
  V l = x.l + x.b.r * t + (b + x.a * t) * y.r;
  return {x.a * a, protect((x.b + cast(y) * x.a) * splat(a), (b + x.a * t) * a),
          seal(c * a), seal(h * a), seal(l * a)};
}
inline J serie(J x, J y, V &pole) {
  V t = x.a + y.a, a = 1. / t, u = x.a * a, v = y.a * a;
  V W = total(x.b), F = total(y.b);
  B d = protect(x.b * v - y.b * u, W * v + F * u);
  V b = total(d), z = v * (x.c + x.h) + u * (y.c + y.h);
  V k = total(protect(x.b + y.b, W + F)) + (x.c + x.h) + (y.c + y.h);
  V c = b * b * a;
  V h = ((2 * b + z) * z + k * c) / (t - k);
  record(pole, k * a);
  V r = v * v, s = u * u;
  return {x.a * v, protect(x.b * r + y.b * s, W * r + F * s),
          seal(r * x.c + s * y.c + c), seal(r * x.h + s * y.h + h),
          seal(r * x.l + s * y.l + 2 * b * d.r * a)};
}
struct Pair {
  V c, h;
};
inline Pair inv(J x, bool all, V &pole) {
  V a = 1. / x.a, aa = a * a;
  V b = total(x.b), z = x.c + x.h, k = b + z;
  V p = k * a;
  record(pole, p);
  V h = ((2 * b + z) * z + p * b * b) / (x.a - k);
  V c = all ? x.c + a * b * b : x.l + 2 * a * b * x.b.r;
  return {seal(aa * c), seal(aa * (x.h + h))};
}
struct Cell {
  A db, dr, fl, fr;
  double r, ri, w1, w2, h;
};
inline J zout(double e, A z) { return {splat(e), cast(z), V{}, V{}, V{}}; }
// non-negative polynomials
struct P {
  V a, b, c, d;
  V val(double t) const { return a + t * (b + t * (c + t * d)); }
  P shift(double t) const {
    return {val(t), b + t * (2 * c + 3 * t * d), c + 3 * t * d, d};
  }
};
inline P operator+(P x, P y) {
  return {x.a + y.a, x.b + y.b, x.c + y.c, x.d + y.d};
}
inline P operator*(P x, V b) { return {x.a * b, x.b * b, x.c * b, x.d * b}; }
inline P times(P x, P y, double t = 0) {
  return {x.a * y.a, x.a * y.b + x.b * y.a, x.a * y.c + x.b * y.b + x.c * y.a,
          x.a * y.d + x.b * (y.c + t * y.d) +
              x.c * (y.b + t * (y.c + t * y.d)) + x.d * y.val(t)};
}
// P l + theta_lost * l1 for mixed 2nd
inline P seal(P x) { return {seal(x.a), seal(x.b), seal(x.c), seal(x.d)}; }
struct Z {
  V a;
  B b;
  V g;
  P c, h, l, l1;
};
// Change the origin of the scale variable by y.
inline Z step(Z x, double t, double u, A y) {
  x.b = protect(x.b + cast(y) * x.g, total(x.b) + total(y) * x.g);
  x.c = seal(x.c.shift(t));
  x.h = seal(x.h.shift(t));
  x.l1 = seal(x.l1.shift(t));
  x.l = seal(x.l.shift(t) + x.l1 * splat(u));
  return x;
}
inline Z e0(V a, A y, double r, double t) {
  double w = total(y);
  P b = {splat(w), splat(r), V{}, V{}}, p = times(b, b) * (a * .5);
  P h = times(p, b) * splat(1. / (3. - w - r * t));
  return {a,
          protect(cast(y) * a, a * w),
          a * r,
          seal(p),
          seal(h),
          seal(b * (a * y.r)),
          seal(b * (a * r))};
}
inline Z add0(Z x, Z y) {
  return {x.a + y.a,        protect(x.b + y.b, total(x.b) + total(y.b)),
          x.g + y.g,        seal(x.c + y.c),
          seal(x.h + y.h),  seal(x.l + y.l),
          seal(x.l1 + y.l1)};
}
inline P mag(B b, V g) { return {total(b), absval(g), V{}, V{}}; }
inline Z mul0(Z x, A y, double a0) {
  double t = total(y), m = t / (1. - .5 * t);
  V a = splat(a0);
  P b = mag(x.b, x.g);
  P c = x.c + b * splat(t);
  c.a += x.a * (.5 * t * t);
  P h = x.h + (x.h + x.c) * splat(m) + b * splat(.5 * m * t);
  h.a += x.a * (t * t * t / (6. - 2 * t));
  P l = x.l + b * splat(y.r);
  l.a += x.b.r * t + x.a * (t * y.r);
  P l1 = x.l1;
  l1.a += absval(x.g) * t;
  return {x.a * a,
          protect((x.b + cast(y) * x.a) * a, (total(x.b) + x.a * t) * a),
          x.g * a,
          seal(c * a),
          seal(h * a),
          seal(l * a),
          seal(l1 * a)};
}
inline Z ser0(Z x, Z y, double rho, V &pole) {
  // x is the edge, hence x.g=0.
  V t = x.a + y.a, a = 1. / t, u = x.a * a, v = y.a * a;
  V W = total(x.b), F = total(y.b);
  B d = protect(x.b * v - y.b * u, W * v + F * u);
  V g = x.g * v - y.g * u;
  P b = mag(d, g), z = (x.c + x.h) * v + (y.c + y.h) * u;
  P k = mag(protect(x.b + y.b, W + F), x.g + y.g) + x.c + x.h + y.c + y.h;
  P c = times(b, b) * a;
  V kmax = k.val(rho);
  P h =
      (times(b * splat(2) + z, z, rho) + times(k, c, rho)) * (1. / (t - kmax));
  record(pole, kmax * a);
  V r = v * v, s = u * u;
  return {x.a * v,
          protect(x.b * r + y.b * s, W * r + F * s),
          x.g * r + y.g * s,
          seal(x.c * r + y.c * s + c),
          seal(x.h * r + y.h * s + h),
          seal(x.l * r + y.l * s + b * (2 * d.r * a)),
          seal(x.l1 * r + y.l1 * s + b * (2 * absval(g) * a))};
}
inline J at0(Z x) { return {x.a, x.b, x.c.a, x.h.a, x.l.a}; }
inline Z addsh(Z x, double e, A z) {
  x.a += splat(e);
  x.b = protect(x.b + cast(z), total(x.b) + splat(total(z)));
  return x;
}
extern "C" double polys(int n, int nk, int m, int nt, const A *dp, const A *dw,
                        const A *de, const double *p, const double *w,
                        const double *e, const double *ss, const double *mu,
                        double *out) {
  assert(n < M && nk % L == 0);
  Cell u[M];
  V peak = {};
  for (int j = 0; j < n - 1; j++) {
    u[j].db = dp[j];
    u[j].dr = neg(dp[j]);
    u[j].fr = dw[j];
    u[j].fl = dw[j] - dp[j];
    u[j].fl.u += jitter * (total(dw[j]) + total(dp[j]));
    u[j].fl.r *= pad;
    u[j].r = p[j + 1] / p[j];
    u[j].ri = p[j] / p[j + 1];
    u[j].w1 = w[j] / p[j + 1];
    u[j].w2 = w[j] / p[j];
    u[j].h = 1. / (p[j] * p[j + 1]);
  }
  J R[M];
  double rl[M], rr[M];
  for (int j = 0; j < n - 1; j++)
    rr[j] = (j ? rr[j - 1] + total(dp[j - 1]) * 2.000001 : 0);
  for (int j = n - 2; j >= 0; j--)
    rl[j] = j >= nt - 2 ? 0 : rl[j + 1] + total(dp[j + 1]) * 2.000001;
  for (int q = 0; q < nk; q += L) {
    V s = load(ss + q), b = load(mu + q);
    Z right = {}, left = {};
    for (int j = n - 2; j >= 1; j--) {
      Cell &v = u[j];
      A d = v.dr;
      Z x = step(addsh(right, e[j + 1], de[j + 1]), 2. * total(d),
                 2.00000001 * d.r, d * 2.);
      Z y = add0(mul0(x, v.db, v.r), e0(s * v.h, d, 1., rr[j]));
      Z t = e0(splat(v.w2), v.fr, 0., rr[j]);
      right = ser0(t, y, rr[j], peak);
      if (j <= nt) {
        A z = u[j - 1].dr;
        R[j] = at0(step(right, 2. * total(z), 2.00000001 * z.r, z * 2.));
      }
    }
    for (int j = 0; j < nt; j++) {
      Cell &v = u[j];
      auto z = at0(addsh(left, e[j], de[j]));
      {
        V x = s / (p[j] * p[j]);
        z.a += x;
        J t = jexp(splat(v.w2), v.fr);
        J y = add(mul(add(R[j + 1], zout(e[j + 1], de[j + 1])), v.db, v.r),
                  jexp(s * v.h, v.dr));
        Pair G = inv(add(z, serie(t, y, peak)), j >= m, peak);
        Pair A = inv(add(t, serie(z, y, peak)), j + 1 >= m, peak);
        double *X = out + 6 * j;
        V h = b / p[j];
        X[0] += sum(h * x * G.h);
        X[1] += sum(h * G.h);
        X[2] += sum(h * A.h);
        X[3] += sum(h * x * G.c);
        X[4] += sum(h * G.c);
        X[5] += sum(h * A.c);
      }
      if (j + 1 < nt) {
        A d = v.db;
        Z x = step(addsh(left, e[j], de[j]), 2. * total(d), 2.00000001 * d.r,
                   d * 2.);
        Z y = add0(mul0(x, v.dr, v.ri), e0(s * v.h, d, 1., rl[j]));
        Z t = e0(splat(v.w1), v.fl, 0., rl[j]);
        left = ser0(t, y, rl[j], peak);
      }
    }
  }
  double f = 0;
  for (int i = 0; i < L; i++)
    f = max(f, peak[i]);
  return f;
}
// For the recurring pair of prices, a single test site is enough.
// No second-order terms from this site are kept separately.
extern "C" double remote(int n, int nk, int nt, const double *dr,
                         const double *wr, const double *zr, const double *p,
                         const double *w, const double *e, const double *ss,
                         const double *mu, double *out) {
  assert(n < M && nt > 1 && nt + 1 < n && nk % L == 0);
  V peak = {};
  int t = nt - 1;
  double shifts[M];
  double y = 0;
  for (int j = t - 1; j >= 0; --j) {
    shifts[j] = y + dr[j];
    y += 2 * dr[j];
  }
  y = 2 * dr[t - 1];
  for (int j = t; j < n - 1; j++) {
    shifts[j] = y + dr[j];
    y += 2 * dr[j];
  }
  auto inc = [](double r) {
    A z = {};
    z.u = r * 1.00000001 + dust;
    return z;
  };
  for (int q = 0; q < nk; q += L) {
    V s = load(ss + q), b = load(mu + q);
    J left = {}, right = {}, edge_left = {};
    for (int j = 0; j < t; j++) {
      J z = add(left, zout(e[j], inc(zr[j])));
      if (j == t - 1)
        edge_left = z;
      J f = add(mul(z, inc(dr[j]), p[j] / p[j + 1]),
                jexp(s / (p[j] * p[j + 1]), inc(shifts[j])));
      J a = jexp(splat(w[j] / p[j + 1]), inc(wr[j] + dr[j]));
      left = serie(a, f, peak);
    }
    J r = {}, a = {};
    for (int j = n - 2; j >= t; j--) {
      J z = add(right, zout(e[j + 1], inc(zr[j + 1])));
      r = add(mul(z, inc(dr[j]), p[j + 1] / p[j]),
              jexp(s / (p[j] * p[j + 1]), inc(shifts[j])));
      a = jexp(splat(w[j] / p[j]), inc(wr[j]));
      right = serie(a, r, peak);
    }
    V x = s / (p[t] * p[t]);
    left = add(left, zout(e[t], inc(zr[t])));
    left.a += x;
    Pair g = inv(add(left, right), true, peak);
    edge_left.a += s / (p[t - 1] * p[t - 1]);
    J edge = jexp(splat(w[t - 1] / p[t - 1]), inc(wr[t - 1]));
    J arm = add(mul(add(right, zout(e[t], inc(zr[t]))), inc(dr[t - 1]),
                    p[t] / p[t - 1]),
                jexp(s / (p[t - 1] * p[t]), inc(dr[t - 1])));
    Pair edge_inv = inv(add(edge, serie(edge_left, arm, peak)), true, peak);
    out[0] += sum(b / p[t - 1] * (edge_inv.c + edge_inv.h));
    out[1] += sum(b / p[t] * x * (g.c + g.h));
    out[2] += sum(b / p[t] * (g.c + g.h));
  }
  double f = 0;
  for (int i = 0; i < L; i++)
    f = max(f, peak[i]);
  return f;
}
