// Rigidity under a single limiting edge or column ratio. See ray-edge.md.
// g++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off ray-edge.cpp -o ray-edge
// The basic interval routines follow ray-periods.cpp.
#include <algorithm>
#include <array>
#include <cfenv>
#include <cfloat>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>
using namespace std;

void check(bool ok, const char *msg = "check failed") {
  if (!ok)
    throw runtime_error(msg);
}
static_assert(FLT_RADIX == 2 && DBL_MANT_DIG == 53 && FLT_EVAL_METHOD == 0);
static_assert(numeric_limits<double>::is_iec559);
inline double lo(double x) { return x - (0x1p-49 * abs(x) + 1e-250); }
inline double hi(double x) { return x + (0x1p-49 * abs(x) + 1e-250); }
struct I {
  double l, h;
  I(double v = 0) : l(v), h(v) {}
  I(double a, double b) : l(a), h(b) {}
  double mid() const { return .5 * (l + h); }
  bool meet(I y) {
    l = max(l, y.l);
    h = min(h, y.h);
    return l <= h;
  }
  double ab() const { return max(abs(l), abs(h)); }
};
I operator+(I x, I y) { return {lo(x.l + y.l), hi(x.h + y.h)}; }
I operator-(I x, I y) { return {lo(x.l - y.h), hi(x.h - y.l)}; }
I operator-(I x) { return {-x.h, -x.l}; }
I operator*(I x, I y) {
  double a = x.l * y.l, b = x.l * y.h, c = x.h * y.l, d = x.h * y.h;
  return {lo(min(min(a, b), min(c, d))), hi(max(max(a, b), max(c, d)))};
}
I operator*(double a, I x) {
  return a >= 0 ? I(lo(a * x.l), hi(a * x.h)) : I(lo(a * x.h), hi(a * x.l));
}
I inv(I x) {
  check(x.l > 0, "positive divisor");
  return {lo(1 / x.h), hi(1 / x.l)};
}
I sq(I x) {
  return {x.l > 0   ? lo(x.l * x.l)
          : x.h < 0 ? lo(x.h * x.h)
                    : 0,
          hi(x.ab() * x.ab())};
}
I sym(double e) { return {-e, e}; }
ostream &operator<<(ostream &o, I x) {
  return o << '[' << x.l << ',' << x.h << ']';
}
I frac(I a, I b) { return {lo(a.l / (a.l + b.h)), hi(a.h / (a.h + b.l))}; }
I power(I a, int k) {
  if (k < 0)
    return inv(power(a, -k));
  I y = 1;
  for (; k; k /= 2, a = a * a)
    if (k % 2)
      y = y * a;
  return y;
}

I operator/(I x, I y) { return x * inv(y); }
I rt(I x) {
  check(x.l >= 0, "sqrt");
  return {lo(sqrt(x.l)), hi(sqrt(x.h))};
}
// Bare prices and one-variable bounds for the mass spread.
constexpr int NE = 1300, NG = 92;
const I tstar(1.27507412558577, 1.27507412558578),
    qstar(.76806244862598, .76806244862599);
I Tprice(double x) {
  I q = x, t = 0, z = 1;
  for (int i = 0; i < NE && z.h > 1e-21; i++, z = z * q)
    t = t + (2 * i + 1) * z / (1 - q * z * z);
  return rt(2 * (1 + q) / (sq(1 - q) * (t + I(0, 2e-14))));
}
I Fprice(double x) {
  I q = x, t = 0, z = 1;
  for (int i = 0; i < NE && z.h > 1e-21; i++, z = z * q)
    t = t + z / (1 - q * z * z);
  return .5 * (1 - q) * t + I(0, 2e-17);
}
I price(I q) { return {Tprice(q.h).l, Tprice(q.l).h}; }
I ratioF(I q) { return {Fprice(q.l).l, Fprice(q.h).h}; }

struct Point {
  I h, w;
};
struct Scalars {
  I q, T, gamma, B;
  vector<Point> grid;
  vector<I> aa;
  I aSum;
  Scalars(I r) : q(r), T(price(q)) {
    constexpr int D = 105;
    I qp[D + 1];
    qp[0] = 1;
    for (int j = 1; j <= D; j++)
      qp[j] = qp[j - 1] * sq(q);
    I gamma0 = 0;
    I hstep = 4 * inv(I(3));
    // Frequency rule for gamma and kappa(E).
    I step = I(.1831440954784867, .1831440954784869);
    for (int j = -NG; j <= NG; j++) {
      I s = power(hstep, j), s2 = sq(s), weight = step * s;
      I a = 2 * (1 - q) / (1 + q), b = 2 * q / (1 + q);
      I left(a.l, (2 / (1 + q)).h), right(0, b.h);
      for (int i = D; i >= 1; i--) {
        I u = left + s2 * qp[i], v = right + s2 / qp[i];
        left = {lo(2 * u.l / (2 * q.h + (1 + q.h) * u.l)),
                hi(2 * u.h / (2 * q.l + (1 + q.l) * u.h))};
        right = {lo(2 * q.l * v.l / (2 + (1 + q.l) * v.l)),
                 hi(2 * q.h * v.h / (2 + (1 + q.h) * v.h))};
      }
      I R = left + right, H = frac(R, s2);
      gamma0 = gamma0 + weight * sq(H);
      grid.push_back({inv(R + s2), weight});
    }
    gamma = gamma0 / (1.00002 * T);
    B = .5 / I(gamma.l) - 1;
    check(B.l > 0, "gamma range");
    I a = q / (1 + q);
    aa.push_back(sq(a));
    for (int j = 2; j <= 60; j++) {
      auto rat = [j](I x) {
        return sq(x) * (1 - power(x, 2 * j - 3)) / (1 - power(x, 2 * j));
      };
      a = a * I(rat(q.l).l, rat(q.h).h);
      aa.push_back(sq(a));
    }
    aSum = T * rt(.5 * (1 + q));
  }
  // Upper endpoint bounds (T_E/T - 1)/E including the limit at E=0.
  I secant(double E) const {
    auto root = [E](I q) {
      I h = (1 + q) * (1 + .5 * I(E));
      return 2 / (h + rt(sq(h) - 4 * q));
    };
    I R(root(q.h).l, root(q.l).h), x = rt(R), sum = 0, tail = 0;
    for (int j = int(aa.size()) - 1; j >= 0; j--) {
      tail = tail + aa[j];
      sum = sq(R) * sum + tail;
    }
    I u = 1 / (1 + x) - (1 + R) * sum / aSum;
    return .5 * (1 + q) * x * u / (1 - q * R);
  }
  double kap(double E) const {
    double s = 0;
    for (auto p : grid)
      s += p.w.l * p.h.l * p.h.l / (1 + E * p.h.l);
    return s * .999979;
  }
  // Try the trial shunt b*u on l <= u <= h.
  bool point(double l, double h, double e) const {
    I diff = 1 + I(l);
    I rhs = (I(e) + sq(tstar) / (rt(diff) * (1 + rt(diff)))) / T;
    double a = 0, b = 4;
    auto ok = [&](double k) { return (k * I(kap(hi(k * h)))).l > rhs.h; };
    if (!ok(b))
      return false;
    for (int i = 0; i < 16; i++) {
      double k = .5 * (a + b);
      if (ok(k))
        b = k;
      else
        a = k;
    }
    I chi = secant(max(0., lo(b * l)));
    I gap = .5 / (1 + I(h)) - B / (1 + rt(1 - B * h)) - b * chi;
    return gap.l > 0;
  }
  bool covers(double lower, double slope) const {
    double extra = (sq(T) * ratioF(q) - sq(tstar)).h;
    auto rec = [&](auto self, double l, double h, int depth) -> bool {
      double e = min(slope, l > 0 ? hi(extra / l) : slope);
      if (extra < 0 && h > 0)
        e = hi(extra / h);
      if (point(l, h, e))
        return true;
      if (depth == 0)
        return false;
      double m = .5 * (l + h);
      return self(self, l, m, depth - 1) && self(self, m, h, depth - 1);
    };
    return rec(rec, lower, .305, 21);
  }
};
I derivative(I q) {
  I s = 0, u = 0, sp = 0, up = 0, z = 1;
  for (int j = 0; j < 180; j++, z = z * q) {
    int n = 2 * j + 1;
    I p = sq(z) * q, t = z / (1 - p), v = (t / q) * (j + n * p / (1 - p));
    s = s + n * t;
    u = u + t;
    sp = sp + n * v;
    up = up + v;
  }
  return sq(price(q)) * ratioF(q) *
             (1 / (1 + q) + 1 / (1 - q) + up / u - sp / s) +
         sym(1e-10);
}
constexpr double B1 = .155, B2 = .157, B3 = .162, B4 = .166, C = 2.86;
double capB(double q) {
  return q <= .785 ? B1 : q <= .800 ? B2 : q <= .860 ? B3 : B4;
}
void coverScalar() {
  for (double l = .767; l < .769;) {
    double h = l + .00001;
    I d = derivative({l, h});
    check(d.h < 1.94 && d.l > 0);
    l = h;
  }
  int total = 0;
  double left = .65;
  for (double stop : {.767, .76888, .785, .800, .86, .96}) {
    while (left < stop) {
      double right = min(stop, left + .0004);
      for (;;) {
        I q(left, right);
        Scalars s(q);
        double lower = max(0., (C * (q - qstar)).l);
        double slope = numeric_limits<double>::infinity();
        if (left >= .767 && right <= .76888)
          slope = (1.94 / I(C)).h;
        if (lower <= 0 && !isfinite(slope))
          check((sq(s.T) * ratioF(q)).h < sq(tstar).l);
        if (s.B.h < capB(right) && (lower > .305 || s.covers(lower, slope))) {
          if (q.l <= .768073 && q.h >= .76806)
            check(s.kap(.0001) > .8);
          break;
        }
        check(right - left > 1e-8, "spread subdivision");
        right = .5 * (left + right);
      }
      left = right;
      ++total;
    }
  }
  check(Tprice(.766).l > 1.2751, "tube entry");
  cout << "scalar boxes " << total << endl;
}

// The homogeneous solution with all marks at equality.
constexpr int N = 160, J = 130, NC = N + J + 1, PERIOD = 2048;
struct Coeff {
  I ar[NC + 1], br[NC + 1];
  Coeff(I q) {
    I r = rt(q), u = 1;
    for (int j = 1; j <= NC; j++) {
      I v = u * sq(q);
      ar[j] = j == 1 ? -r / (1 + q) : r * (q - u) / (1 - v);
      br[j] = r * (1 - u * q) / (1 - v);
      u = v;
    }
  }
  I trial(double b) const {
    I x = 1, s = 0;
    for (int j = 1; j <= 145; j++) {
      I y = x * br[j] * b;
      s = s + x * (2 * y - x);
      x = y;
    }
    return s + sym(1e-15);
  }
  // Bisection only proposes endpoints. Both signs are checked with intervals.
  I root() const {
    double l = .855, h = .877;
    for (int i = 0; i < 42; i++) {
      double v = .5 * (l + h), x = 1, s = 0;
      for (int j = 1; j <= 145; j++) {
        double y = x * br[j].mid() * v;
        s += x * (2 * y - x);
        x = y;
      }
      if (s > 0)
        h = v;
      else
        l = v;
    }
    l -= 1e-12;
    h += 1e-12;
    check(l > .855 && h < .877 && trial(l).h < 0 && trial(h).l > 0, "root");
    return {l, h};
  }
};
struct Data {
  I q, beta, a[NC + 1], b[NC + 1], sa, sb, mass, c, chi, kappa, f, g;
  Data(I q0, const Coeff &L, const Coeff &R, I be, const Data *first = nullptr,
       const Data *last = nullptr)
      : q(q0), beta(be) {
    I ia = 0, ib = 0, jb = 0;
    sa = 1;
    sb = 1;
    a[0] = 1;
    b[0] = 1;
    for (int j = 1; j <= NC; j++) {
      I ar = j == 1 ? I(R.ar[j].l, L.ar[j].h) : I(L.ar[j].l, R.ar[j].h);
      a[j] = a[j - 1] * beta * ar;
      b[j] = b[j - 1] * beta * I(L.br[j].l, R.br[j].h);
      sa = sa + sq(a[j]);
      sb = sb + sq(b[j]);
      ia = ia + j * sq(a[j]);
      ib = ib + j * sq(b[j]);
      jb = jb + (2 * j - 1) * b[j] * b[j - 1];
    }
    for (auto p : {&sa, &sb, &ia, &ib, &jb})
      *p = *p + sym(1e-21);
    c = rt(sa * sb);
    kappa = c / sa;
    chi = (1 + q) / (2 * rt(q));
    mass = (beta + 1 / beta) / chi - 1;
    if (first && last) {
      check(c.meet({last->c.l, first->c.h}), "marked price");
      check(mass.meet({first->mass.l, last->mass.h}), "marked mass");
    }
    I slope = chi * beta / (1 - sq(beta));
    f = c * (mass * slope * (.5 - 2 * ia / sa) - .5);
    g = -2 * c * (mass - 1) * slope * (jb - ib) / sb;
  }
};
struct Ref {
  Coeff L, R;
  Data left, right, span;
  Ref(I q)
      : L(q.l), R(q.h), left(q.l, L, L, L.root()), right(q.h, R, R, R.root()),
        span(q, L, R, {right.beta.l, left.beta.h}, &left, &right) {}
};

// Periodic quadrature for the completion-of-squares costs.
I Cosine[PERIOD], Sine[PERIOD];
void initangles() {
  Cosine[0] = 1;
  Cosine[PERIOD / 2] = -1;
  Cosine[PERIOD / 4] = 0;
  for (int n = PERIOD / 8; n >= 1; n /= 2) {
    for (int j = n; j < PERIOD / 4; j += 2 * n)
      Cosine[j] = rt(.5 * (1 + Cosine[2 * j]));
    for (int j = n; j < PERIOD / 4; j += 2 * n)
      Cosine[PERIOD / 2 - j] = -Cosine[j];
  }
  for (int j = 1; j < PERIOD / 2; j++)
    Cosine[PERIOD - j] = Cosine[j];
  for (int j = 0; j < PERIOD; j++)
    Sine[j] = Cosine[(5 * PERIOD / 4 - j) % PERIOD];
}
struct Polys {
  I F0[N + 1], F1[N + 1], Br[N + 1], Bi[N + 1];
  Polys(const Data &d) {
    I A[N + 1], Y[N + 2], r = rt(d.q), rn = 1;
    check(d.kappa.l > 1 && d.kappa.h < 2, "kappa");
    for (int n = 0; n <= N + 1; n++) {
      I x = 0, y = 0;
      for (int j = 0; j <= J; j++) {
        x = x + d.a[j] * d.a[j + n];
        y = y + d.b[j] * d.b[j + n];
      }
      Y[n] = y / d.kappa + sym(3e-14);
      if (n <= N) {
        I ar = x * d.kappa / rn + sym(3e-14);
        A[n] = ar * rn;
        Br[n] = n ? ar * (1 + sq(rn)) : d.c;
        Bi[n] = n ? ar * (1 - sq(rn)) : I(0);
      }
      rn = rn * r;
    }
    rn = 1;
    for (int n = 0; n <= N; n++) {
      I w = n ? 4 * rn / (1 + sq(rn)) : I(1);
      F0[n] = n ? w * A[n] : d.c;
      F1[n] = n ? w * (A[n] + 2 * Y[n] - Y[n - 1] - Y[n + 1]) : 2 * d.c;
      rn = rn * r;
    }
    I w = 1, norm = 0, diff = 0;
    for (int n = 0; n <= N; n++) {
      I z = max(F0[n].ab(), F1[n].ab());
      diff = diff + (w - 1) * z;
      norm = norm + w * (z + Br[n].ab() + Bi[n].ab());
      w = w * 1.02;
    }
    check(diff.h < .106 && norm.h < 28, "strip");
  }
  pair<double, double> costs() const {
    I c0 = 0, c1 = 0;
    for (int j = 0; j <= PERIOD / 2; j++) {
      I f = F0[0], g = F1[0], x = Br[0], y = 0;
      for (int n = 1; n <= N; n++) {
        int k = (n * j) % PERIOD;
        I c = Cosine[k], s = Sine[k];
        f = f + F0[n] * c;
        g = g + F1[n] * c;
        x = x + Br[n] * c;
        y = y + Bi[n] * s;
      }
      for (auto p : {&x, &y, &f, &g})
        *p = *p + sym(1e-7);
      double m = (j == 0 || j == PERIOD / 2) ? 1 : 2;
      c0 = c0 + m * (sq(f - x) + sq(y)) / (2 * f);
      c1 = c1 + m * (sq(g - 2 * x) + 4 * sq(y)) / (2 * g);
    }
    return {(c0 / PERIOD + 1e-11).h, (c1 / PERIOD + 1e-11).h};
  }
};

// The two affine bounds with opposite slopes.
bool compare(I q) {
  Ref ref(q);
  auto &d = ref.span;
  Polys p(d);
  auto [A, B] = p.costs();
  I T = price(q), tmax = 1.275159067;
  I U = min(hi(1. + .305), (1 + C * (q - qstar)).h),
    m = 1 - capB(q.h) * (U - 1);
  I X = d.mass * sq(tstar / T), Y = d.mass * sq(tmax / T);
  I delta = tstar - d.c, k = 1 - sq(X) / (U * m),
    V = (U - X) * (X - m) / (U * m);
  I S0 = d.f - (tmax - d.c) + A * (1 - sq(Y) / (U * m));
  I S1 = d.g - 2 * delta + B * k;
  I denom = B * d.f - A * d.g + (2 * A - B) * (I(tstar.l, tmax.h) - d.c);
  I gap = (-S1) * delta - denom * V;
  bool test =
      delta.l > 0 && V.l > 0 && S0.l > 0 && S1.h < 0 && gap.l > 0 &&
      (-S1 - denom * (U - m) / (U * m) * (2 * d.mass * tmax / sq(T))).l > 0;
  return test;
}

void markedChecks() {
  int cells = 0;
  double left = .7680724;
  for (double stop : {.785, .800, .860, .96})
    while (left < stop) {
      double right = min(stop, left + min(.0006, .04 * (left - qstar.l)));
      while (!compare({left, right})) {
        check(right - left > 1e-10, "marked subdivision");
        right = .5 * (left + right);
      }
      left = right;
      ++cells;
    }
  cout << "marked boxes " << cells << endl;
}
// The constant-column case uses the same marked branch.
void columnChecks() {
  int cells = 0;
  double left = .76806;
  while (left < .96) {
    double right = min(.96, left + .0006);
    for (;;) {
      Coeff L(left), R(right);
      Data d({left, right}, L, R, {R.root().l, L.root().h});
      I target = 27 * sq(1 - d.q) / (4 * d.q);
      if ((d.f - target * (d.f - d.g)).l > 0 && d.f.l > 0)
        break;
      check(right - left > 1e-10, "column subdivision");
      right = .5 * (left + right);
    }
    left = right;
    ++cells;
  }
  check((Tprice(.65) * Fprice(.96)).h < 1.88, "singleton bound");
  check((Tprice(.65) * Fprice(.76807)).h < 1.29, "bare singleton bound");
  cout << "column boxes " << cells << endl;
}
int main() {
  check(fegetround() == FE_TONEAREST, "rounding");
  initangles();
  coverScalar();
  markedChecks();
  columnChecks();
}
