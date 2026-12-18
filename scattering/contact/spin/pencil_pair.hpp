// Stationary evaluation of the central Schur operator.
// Total order s<=2m+1 only requires the transverse graph through m.
#pragma once
#include "pencil44.hpp"
namespace diagonal {
using Scalar = std::map<Power, F>;
inline void trim(Scalar &p) {
  for (auto it = p.begin(); it != p.end();)
    if (it->second == 0)
      it = p.erase(it);
    else
      ++it;
}
inline int choose(int m, int k) {
  int x = 1;
  for (int i = 1; i <= k; i++)
    x = x * (m + 1 - i) / i;
  return x;
}
// For r^8 dr w tau^s u^k, the left Mellin degree is c-alpha.
inline void fold(Scalar &q, int s, int k, int b, int d, F x) {
  F c = 3 * s / 2 - 10 - 2 * k;
  for (int n = 0; n <= b; n++)
    q[{k, d + n}] += x * ((n % 2) ? -1 : 1) * choose(b, n) * c.pow(b - n);
}
inline Scalar adjoint(const Scalar &q, int s, F scale = 1) {
  Scalar u;
  for (auto [p, x] : q)
    fold(u, s, p.first, p.second, 0, x * scale);
  trim(u);
  return u;
}
struct FastDot {
  vector<F> tmp;
  FastDot() : tmp(2062274) {}
  void load(const Vec &v) {
    for (auto [i, x] : v)
      tmp[i] = x * space.mult.at(i);
  }
  void unload(const Vec &v) {
    for (auto a : v)
      tmp[a.first] = 0;
  }
  F apply(const Vec &v) const {
    // At most 2^22 summands < p^2. Reduce every eight summands.
    uint64_t sum = 0;
    int t = 0;
    for (auto [i, x] : v) {
      sum += uint64_t(tmp[i].a) * x.a;
      if (++t == 8) {
        sum %= prime;
        t = 0;
      }
    }
    return F(sum % prime);
  }
};
struct Term {
  int u, d, deg, y;
  const Vec *v;
};
inline vector<Term> terms(const Jet &J) {
  vector<Term> v;
  for (auto &[p, P] : J)
    for (int l = 0; l < int(P.size()); l++)
      for (int k = 0; k < int(P[l].size()); k++)
        if (!P[l][k].empty())
          v.push_back({p.first, p.second, l, k, &P[l][k]});
  return v;
}
inline F moment(const Branches &B, int d, int k) {
  assert(d % 2 == 0);
  return k % 2 ? F(0) : B.moment[d / 2][k / 2];
}
inline void pair_term(Scalar &q, const Branches &B, int s, int i, const Jet &a, int j, const Jet &b,
                      FastDot &table) {
  int r = s - i - j, n = r / 2;
  assert(r >= 1);
  auto left = terms(a), right = terms(b);
  F h = F(1) / 2, quarter = h * h, weight = F(2).pow(std::max(0, n - 1));
  for (auto &l : left) {
    auto put = [&](const Vec &v, int extra, int yp, F scale, bool radial = false) {
      if (v.empty())
        return;
      table.load(v);
      for (auto &z : right) {
        int D = l.deg + z.deg + extra, Y = l.y + z.y + yp;
        if (Y % 2)
          continue;
        F t = table.apply(*z.v);
        if (t == 0)
          continue;
        int k = l.u + z.u, d = z.d, p = l.d;
        F e = moment(B, D, Y) * t;
        if (!radial)
          fold(q, s, k, p, d, e * scale);
        else {
          F f = h * (z.deg + 4 * z.u + 8 - 3 * j);
          F radius = t * (moment(B, D + 2, Y) + moment(B, D + 2, Y + 2));
          F anis =
              t * (moment(B, D + 4, Y) - 2 * moment(B, D + 4, Y + 2) + moment(B, D + 4, Y + 4));
          fold(q, s, k, p, d, -(f * (f + 7) + 6) * e + (f + 4) * radius - quarter * anis);
          fold(q, s, k, p, d + 1, -(2 * f + 7) * e + radius);
          fold(q, s, k, p, d + 2, -e);
          fold(q, s, k + 1, p, d, -2 * e);
        }
      }
      table.unload(v);
    };
    const auto &v = *l.v;
    if (r == 1) {
      put(map(LX, v), 1, 0, 1);
      put(map(LY, v), 1, 1, 1);
    } else {
      if (r == 2) {
        put(v, 0, 0, 1, true);
        put(map(KZ, v), 0, 0, -h);
      }
      for (int t = 0; t < 2; t++) {
        if (r % 2)
          put(twist(t, v), r - 2, t * (r - 2), -4 * n * weight);
        else
          put(tilt(t, v) + v, r - 2, t * (r - 2), -(2 * n - 1) * weight);
      }
    }
  }
}
inline Scalar stationary(const Branches &B, int out, const vector<Jet> &l, const vector<Jet> &z,
                         int s, int m, FastDot &t) {
  assert(s <= 2 * m + 1 && s > m);
  Scalar q;
  for (int i = 0; i < s - m; i++)
    for (int j = 0; j <= m; j++)
      pair_term(q, B, s, i, l.at(i), j, z.at(j), t);
  for (auto &x : q)
    x.second = x.second / B.norm.at(out);
  trim(q);
  return q;
}
} // namespace diagonal
