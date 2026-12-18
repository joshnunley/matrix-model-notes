// Formal zero-energy recurrence on diagonal matrices.
// d indexes homogeneous degree, k the power of y in x^(d-k)y^k.
// Coefficients of tau^m, tau = epsilon/sqrt(2).
#pragma once
#include "field.hpp"
namespace diagonal {
using Form = vector<Vec>;
using Poly = vector<Form>;
inline Poly zero(int m) {
  Poly a(2 * m + 1);
  for (int d = m % 2; d <= 2 * m; d += 2)
    a[d].resize(d + 1);
  return a;
}
inline void add(Poly &l, F a, const Poly &r) {
  for (int d = 0; d < int(r.size()); d++)
    for (int k = 0; k < int(r[d].size()); k++)
      add(l.at(d).at(k), a, r[d][k]);
}
// Acting with the 16-dimensional transverse Laplacian includes angular
// derivatives of the spinor. Divide by (x^2-y^2)^2 with no remainder.
inline Form delta(const Form &p) {
  int d = int(p.size()) - 1;
  assert(d >= 0);
  Form h(d + 3), q(d + 3);
  const F half = F(1) / 2, quarter = F(1) / 4;
  for (int k = 0; k <= d; k++)
    if (!p[k].empty()) {
      int a = d - k;
      const Vec &v = p[k];
      add(h[k + 2], a * (a + 5), v);
      add(h[k + 2], half, map(KX, v));
      add(h[k], k * (k + 5), v);
      add(h[k], half, map(KY, v));
      Vec tv = map(T, v);
      Vec angle = sq(C, v) + quarter * map(T, tv);
      add(q[k], 2 * (a - k), v);
      add(q[k + 2], 2 * (k - a), v);
      add(q[k], -1, angle);
      add(q[k + 2], -1, angle);
      add(q[k + 1], -2, map(C, tv));
    }
  Form g(std::max(0, d - 1));
  assert(h[0].empty() && h[1].empty() && h[d + 1].empty() && h[d + 2].empty());
  for (int k = 0; k <= d + 2; k++) {
    if (k >= 2)
      add(q[k], 2, q[k - 2]);
    if (k >= 4)
      add(q[k], -1, q[k - 4]);
    if (k <= d - 2)
      g[k] = q[k] + h[k + 2];
    else
      assert(q[k].empty());
  }
  return g;
}
// Insert -H_{m-j}[j] P_j into the right-hand side at order m.
inline void source(Poly &b, int m, int j, const Poly &p, int alpha = -9) {
  int r = m - j, n = r / 2;
  assert(r > 0);
  const F half = F(1) / 2, quarter = F(1) / 4;
  auto weight = F(2).pow(n - 1 >= 0 ? n - 1 : 0);
  for (int d = j % 2; d < int(p.size()); d += 2)
    for (int k = 0; k <= d; k++) {
      auto &v = p[d][k];
      if (v.empty())
        continue;
      if (r == 1) {
        add(b[d + 1][k], -1, map(LX, v));
        add(b[d + 1][k + 1], -1, map(LY, v));
        continue;
      }
      if (r == 2) {
        F l = half * (d + 2 * alpha + 8 - 3 * j);
        add(b[d][k], l * (l + 7) + 6, v);
        add(b[d][k], half, map(KZ, v));
        add(b[d + 2][k], -l - 4, v);
        add(b[d + 2][k + 2], -l - 4, v);
        add(b[d + 4][k], quarter, v);
        add(b[d + 4][k + 2], -half, v);
        add(b[d + 4][k + 4], quarter, v);
      }
      int h = r - 2;
      for (int a = 0; a <= 1; a++) {
        auto &dest = b[d + h][k + a * h];
        if (r % 2)
          add(dest, 4 * n * weight, twist(a, v));
        else
          add(dest, (2 * n - 1) * weight, tilt(a, v) + v);
      }
    }
}
// Solve downwards in polynomial degree. The non-invertible part at d=0
// is kept as a residual. A trial constant in order m-2 removes it.
inline Vec solve(Poly &b, int m) {
  const F half = F(1) / 2; // The height check changes field between passes.
  Vec residual;
  for (int d = 2 * m - m % 2; d >= 0; d -= 2) {
    auto &f = b[d];
    F div[17];
    for (int j = 0; j <= 16; j++)
      if (d + j)
        div[j] = F(d + j).inv();
    for (auto &v : f) {
      int h = 0;
      for (auto [i, x] : v) {
        int j = space.fast[i];
        if (!d && !j)
          residual.emplace_back(i, x);
        else
          v[h++] = {i, x * div[j]};
      }
      v.resize(h);
    }
    Form g = delta(f);
    if (d >= 2)
      for (int k = 0; k <= d - 2; k++)
        add(b[d - 2][k], half, g[k]);
  }
  return residual;
}
inline size_t nnz(const Poly &p) {
  size_t n = 0;
  for (auto &f : p)
    for (auto &v : f)
      n += v.size();
  return n;
}
inline vector<Poly> make_wave(int limit, int alpha = -9) {
  assert(alpha == -9 || alpha == 2);
  Vec v = vacuum();
  vector<Poly> p{Poly{Form{v}}};
  for (int m = 1; m <= limit; m++) {
    Poly b = zero(m);
    for (int j = 0; j < m; j++)
      source(b, m, j, p[j], alpha);
    Vec res = solve(b, m);
    if (m >= 4 && m % 2 == 0) {
      int j = m - 2;
      Poly u = zero(2);
      source(u, m, j, p[0], alpha);
      source(u, m, j + 1, p[1], alpha);
      Vec response = solve(u, 2);
      F indicial = F(3 * j) * (3 * j - (4 * alpha + 14)) / 4;
      assert(response == indicial * v);
      F coef = -dot(res, v) / (8 * indicial);
      assert((res + coef * response).empty());
      add(p[j], coef, p[0]);
      add(p[j + 1], coef, p[1]);
      add(b, coef, u);
      cerr << "fixed constant at " << j << " " << coef << "  ";
    } else
      assert(res.empty());
    cerr << "order " << m << ", " << nnz(b) << " entries" << endl;
    p.emplace_back(std::move(b));
  }
  return p;
}
} // namespace diagonal
