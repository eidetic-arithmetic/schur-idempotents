#include <algorithm>
#include <cassert>
#include <cmath>
#include <vector>
using namespace std;
constexpr int maxn = 450;

// Sites i = 0,...,n-1. Test last site t-1, hessian through m-1.
// Raw layout (c_i, b_i, a_i) including a zero final edge.
// Sources log p (inverse shunt), dz/p, log w; before z changes from p.
// H moments E(a,c) = mu B_ac^2 D_a D_c. Middle factor M_a.
// The caller applies the chain rule to go to the ratio variables.
struct N {
  double u, C, g, sh, cl, cr, l, r, f, h;
};
using R = double;
extern "C" void chain(int n, int t, int m, int k, int f, const int *src,
                      const R *p, const R *w, const R *z, const R *s2,
                      const R *mu, double *val, double *J, double *E,
                      double *M) {
  N a[maxn];
  assert(m <= t && t <= n && n < maxn);
  int d = 3 * n;
  int row[3 * maxn];
  fill(row, row + 3 * m, -1);
  for (int i = 0; i < f; i++)
    row[src[i]] = i;
  const int size = f * (f + 1) / 2;
  for (int y = 0; y < k; y++) {
    R s = s2[y], b = mu[y];
    auto middle = [&](int i, double v) {
      int a = row[i];
      if (a >= 0)
        M[y * f + a] = v;
    };
    auto save = [&](int i, int j, double v) {
      int a = row[i], c = row[j];
      if (a >= 0 && c >= 0)
        E[y * size + a * (2 * f - 1 - a) / 2 + c] = v;
    };
    for (int j = 0; j < n; j++) {
      a[j].u = s / p[j];
      a[j].sh = z[j] + a[j].u;
    }
    a[0].l = a[n - 1].r = 0;
    for (int j = 0; j < n - 1; j++) {
      R l = a[j].l + a[j].sh, g = 1 / (w[j] + l);
      a[j].f = l;
      a[j].cl = l * g;
      a[j + 1].l = a[j].cl * w[j];
    }
    for (int j = n - 1; j > 0; j--) {
      R r = a[j].r + a[j].sh, g = 1 / (w[j - 1] + r);
      a[j - 1].h = r;
      a[j - 1].cr = r * g;
      a[j].g = w[j - 1] * g;
      a[j - 1].r = a[j - 1].cr * w[j - 1];
    }
    for (int i = 0; i < t; i++) {
      auto &A = a[i];
      int k0 = 3 * i;
      R c = A.l + A.r + z[i], g = 1 / (c + A.u), cg = c * g, gp = cg / p[i],
        bg = b * g;
      val[k0] += b * gp;
      val[k0 + 1] += bg;
      R f = i == n - 1 ? 0 : A.f * A.h / (A.f + A.h);
      R e = i == n - 1 ? 0 : 1 / (w[i] + f),
        ga = i == n - 1
                 ? 0
                 : A.cl / (A.h + w[i] * A.cl); // potential on right of edge
      val[k0 + 2] += b * e;
      if (i < m) {
        middle(k0, -g * A.u);
        middle(k0 + 1, g * p[i]);
        middle(k0 + 2, -e * f);
      }
      // Unit mass versions on site and the next edge, symmetric.
      // upper right j>=i. Multiply by 1/mass after reflecting.

      double *P = J + k0 * d, *Z = P + d, *W = Z + d;
      double vp = -b * cg * cg, vz = bg * (A.u * g) * p[i],
             zz = -bg * (p[i] * g) * p[i];
      double we = i == n - 1 ? 0 : e * w[i];
      P[k0] += vp;
      P[k0 + 1] += vz;
      Z[k0 + 1] += zz;
      W[k0 + 2] -= b * we * we;
      if (i < m) {
        save(k0, k0, .5 * (1 - 2 * A.u * g) * (-vp)); // special diagonal
        save(k0, k0 + 1, -vz);
        save(k0 + 1, k0 + 1, -zz);
        save(k0 + 2, k0 + 2, b * we * we);
      }
      if (i + 1 == n)
        continue;
      R v0 = bg * A.u * g, v1 = -bg * p[i] * g, v2 = -b * ga * ga * w[i];
      R to = w[i] * A.cr * A.cr, P0 = v0 * to, Z0 = v1 * to;
      P[k0 + 2] += P0;
      Z[k0 + 2] += Z0;
      if (i < m) {
        save(k0, k0 + 2, -P0);
        save(k0 + 1, k0 + 2, -Z0);
      }
      for (int j = i + 1; j < n; j++) {
        int k1 = 3 * j;
        R u = a[j].u, v = p[j], z0 = j == n - 1 ? 0 : w[j] * a[j].cr * a[j].cr;
        R coef = a[j].g * a[j].g;
        v0 *= coef;
        v1 *= coef;
        if (j > i + 1)
          v2 *= coef;
        double V[] = {v0, v1, v2};
        for (int l = 0; l < 3; l++) {
          double *X = P + l * d + k1;
          X[0] -= V[l] * u;
          X[1] += V[l] * v;
          X[2] += V[l] * z0;
          if (j < m) {
            save(k0 + l, k1, V[l] * u);
            save(k0 + l, k1 + 1, -V[l] * v);
            save(k0 + l, k1 + 2, -V[l] * z0);
          }
        }
        if (v0 + abs(v1) + abs(v2) < 1.e-82)
          break;
      }
    }
  }
  // reflect and divide
  for (int i = 0; i < 3 * t; i++) {
    double a = i % 3 == 2 ? (i / 3 == n - 1 ? 1 : w[i / 3]) : p[i / 3];
    double *X = J + i * d;
    for (int j = i + 1; j < 3 * t; j++)
      J[j * d + i] = X[j];
    for (int j = 0; j < 3 * n; j++)
      X[j] /= a;
  }
}
// turn ordered triples into raw tensor with second-order chain terms
extern "C" void unfold(int n, int m, const int *src, const double *P,
                       const double *J, const double *X, const double *diag,
                       double *out) {
  int y = 0;
  for (int a = 0; a < m; a++)
    for (int c = a; c < m; c++) {
      int i = src[a], k = src[c];
      double j = J[i * 3 * n + k] * P[i];
      for (int b = a; b <= c; b++) {
        int u = src[b];
        double v = X[y * m + b];
        // Middle edge if endpoint coincides
        if (u % 3 == 2 && (a == b || b == c))
          v -= j;
        // derivative of inverse p shunt plus outer factor
        if (i % 3 == 0 && a == b)
          v -= j;
        if (k % 3 == 0 && b == c)
          v -= j;
        if (a == c && i % 3 == 0)
          v = diag[a] + .5 * j;
        double A = v / P[i], B = v / P[u], C = v / P[k];
        out[(a * m + b) * m + c] = out[(a * m + c) * m + b] = A;
        out[(b * m + a) * m + c] = out[(b * m + c) * m + a] = B;
        out[(c * m + a) * m + b] = out[(c * m + b) * m + a] = C;
      }
      ++y;
    }
  for (int i = 0; i < m; i++)
    for (int j = 0; j < m; j++) {
      int v = src[j];
      if (v % 3 == 1) {
        double x = .5 * J[3 * n * src[i] + v];
        out[(i * m + j - 1) * m + j] += x;
        out[(i * m + j) * m + j - 1] += x;
      } else {
        out[(i * m + j) * m + j] +=
            (v % 3 == 2 || i != j ? .5 : -.5) * J[3 * n * src[i] + v];
      }
    }
}
