// A regular test field summed over all three simple singular axes.
// Units r*g_r/sqrt(C), sign(det) suppressed. The physical field
// for one axis is U. H(chi U) = omega*(chi A + (L chi) B + (L^2 chi) C).
#pragma once
#include "diagonal.hpp"
namespace diagonal {
using Wave = vector<Poly>;
inline Wave zeros(int top) {
  Wave w;
  for (int i = 0; i <= top; i++)
    w.emplace_back(zero(i));
  return w;
}
inline void shift(Poly &dest, const Poly &v, int a, int b, F coeff) {
  if (coeff == 0)
    return;
  for (int d = 0; d < int(v.size()); d++)
    for (int k = 0; k < int(v[d].size()); k++)
      add(dest.at(d + a + b).at(k + b), coeff, v[d][k]);
}
// Multiply by ((1-2 tau^2 x^2)(1-2 tau^2 y^2))^alpha.
inline Wave det_power(const Wave &p, F alpha, int top) {
  auto w = zeros(top);
  vector<F> c{1};
  for (int j = 0; j < top / 2; j++)
    c.push_back(c.back() * 2 * (j - alpha) / (j + 1));
  for (int k = 0; k <= top && k < int(p.size()); k++)
    for (int j = k; j <= top; j += 2)
      for (int i = 0; i <= (j - k) / 2; i++)
        shift(w[j], p[k], j - k - 2 * i, 2 * i, c[i] * c[(j - k) / 2 - i]);
  return w;
}
inline void raise(Poly &dest, int d, int k, F c, const Vec &v) {
  add(dest.at(d + 2).at(k), c, v);
  add(dest.at(d + 2).at(k + 2), c, v);
}
inline array<Wave, 3> direct(const Wave &u, int high) {
  auto a = zeros(high), b = zeros(high), c = zeros(high);
  for (int j = 0; j < int(u.size()); j++)
    for (int d = j % 2; d < int(u[j].size()); d += 2) {
      const auto &f = u[j][d];
      auto lap = delta(f);
      const F half = F(1) / 2, quarter = F(1) / 4, l = F(10 + d - 3 * j) / 2;
      for (int k = 0; k <= d - 2; k++)
        add(a[j][d - 2][k], -half, lap[k]);
      for (int k = 0; k <= d; k++) {
        auto &v = f[k];
        if (v.empty())
          continue;
        Vec h = v;
        for (auto &e : h)
          e.second = e.second * (space.fast[e.first] + d);
        h.erase(std::remove_if(h.begin(), h.end(), [](auto x) { return x.second == 0; }), h.end());
        add(a[j][d][k], 1, h);
        add(a[j + 1][d + 1][k], 1, map(LX, v));
        add(a[j + 1][d + 1][k + 1], 1, map(LY, v));
        auto &t = a[j + 2];
        add(t[d][k], -l * (l + 9), v);
        add(t[d][k], -half, map(KZ, v));
        raise(t, d, k, l + 5, v);
        add(t[d + 4][k], -quarter, v);
        add(t[d + 4][k + 2], half, v);
        add(t[d + 4][k + 4], -quarter, v);
        add(c[j + 2][d][k], -1, v);
        add(b[j + 2][d][k], -2 * l - 9, v);
        raise(b[j + 2], d, k, 1, v);
        for (int side : {0, 1}) {
          auto tt = tilt(side, v), tw = twist(side, v);
          F w = 1;
          for (int i = 1; j + 2 * i <= high; i++, w *= 2) {
            int m = j + 2 * i, e = d + 2 * i - 2, n = k + side * (2 * i - 2);
            auto &r = a[m];
            add(r[e][n], 2 * (side ? k : d - k) * w, v);
            add(r[e + 2][n + 2 * side], -2 * w, v);
            if (i > 1) {
              add(r[e][n], -2 * l * w, v);
              raise(r, e, n, w, v);
              add(b[m][e][n], -2 * w, v);
            }
            add(r[e][n], -(2 * i - 1) * w, tt);
            if (m < high)
              add(a[m + 1][e + 1][n + side], -4 * i * w, tw);
          }
        }
      }
    }
  return {std::move(a), std::move(b), std::move(c)};
}
// Alternate evaluation using the conjugated Hamiltonian series.
inline Wave via_flat(const Wave &u, int top) {
  auto w = det_power(u, F(1) / 2, top), a = zeros(top);
  for (int i = top; i >= 0; i--) {
    for (int j = 0; j < i; j++)
      source(a[i], i, j, w[j], 2);
    for (int d = i % 2; d < int(w[i].size()); d += 2) {
      auto &f = w[i][d];
      auto lap = delta(f);
      for (int k = 0; k <= d - 2; k++)
        add(a[i][d - 2][k], F(1) / 2, lap[k]);
      for (int k = 0; k <= d; k++)
        for (auto &e : f[k])
          e.second *= -(space.fast[e.first] + d);
      for (int k = 0; k <= d; k++)
        if (d == 0) {
          Vec v;
          for (auto e : f[k])
            if (e.second != 0)
              v.push_back(e);
          f[k] = std::move(v);
        }
    }
    add(a[i], 1, w[i]);
  }
  for (auto &p : a)
    for (auto &f : p)
      for (auto &v : f)
        for (auto &e : v)
          e.second = -e.second;
  return det_power(a, -F(1) / 2, top);
}
inline array<Wave, 3> regular_test(int m, int power, bool check) {
  assert(m >= 5 && m <= 10 && power >= 2 && power <= 4);
  auto grow = make_wave(m + 2, 2);
  auto core = det_power(grow, -power - F(1) / 2, m);
  auto u = det_power(core, power, m + 4 * power);
  int end = m + 4 * power + 2;
  auto abc = direct(u, end + 4);
  for (int j = 0; j <= m; j++)
    assert(nnz(abc[0][j]) == 0);
  for (int k : {0, 1, 2}) {
    for (int j = end + 1; j <= end + 4; j++)
      assert(nnz(abc[k][j]) == 0);
    abc[k].resize(end + 1);
  }
  if (check)
    assert(abc[0] == via_flat(u, end));
  for (int j = 0; j <= end; j++)
    cerr << "abc " << j << " " << nnz(abc[0][j]) << " " << nnz(abc[1][j]) << " " << nnz(abc[2][j])
         << endl;
  return abc;
}
} // namespace diagonal
