// Expansion of the graph over the central fast vacuum at total spin 44.
// The external Mellin degree is alpha, spectral variable u=E r^2.
#pragma once
#include "wave44.hpp"
namespace diagonal {
using Power = std::pair<int, int>; // u^k alpha^d
using Jet = std::map<Power, Poly>;
using Response = std::map<Power, std::array<F, 3>>;
struct Branches {
  std::array<Vec, 3> v;
  std::array<F, 3> norm;
  F moment[45][45]{};
  Branches() : v(seeds()) {
    for (int i = 0; i < 3; i++)
      norm[i] = dot(v[i], v[i]);
    moment[0][0] = 1;
    for (int n = 1; n < 45; n++) {
      auto &t = moment[n];
      if (n % 2 == 0)
        t[n / 2] = F(7) / (F(4).pow(n / 2) * (7 + n));
      else
        t[n / 2] = t[n / 2 + 1] = moment[n - 1][n / 2] / 2;
      for (int k = n / 2 - 1; k >= 0; k--)
        t[n - k] = t[k] = moment[n - 1][k] - t[k + 1];
    }
    F rise = 1;
    for (int n = 1; n < 45; n++) {
      rise *= 7 + n;
      for (int k = 0; k <= n; k++)
        moment[n][k] *= rise;
    }
  }
  std::array<F, 3> split(const Vec &a) const {
    std::array<F, 3> out{};
    for (int i = 0; i < 3; i++)
      out[i] = dot(v[i], a) / norm[i];
    return out;
  }
  Vec join(const std::array<F, 3> &a) const {
    Vec out;
    for (int i = 0; i < 3; i++)
      add(out, a[i], v[i]);
    return out;
  }
  Vec mean(const Poly &a) const {
    Vec res;
    for (int d = 0; d < int(a.size()); d += 2)
      for (int k = 0; k <= d; k += 2) {
        auto z = grade(0, a.at(d).at(k));
        add(res, moment[d / 2][k / 2], z);
      }
    return res;
  }
};
inline Poly &get(Jet &a, int m, int k, int d) {
  auto &p = a[{k, d}];
  if (p.empty())
    p = zero(m);
  return p;
}
inline size_t count(const Jet &a) {
  size_t n = 0;
  for (auto &t : a)
    n += nnz(t.second);
  return n;
}
inline void insert_negative(Jet &out, int m, int j, const Jet &P) {
  // -V_{m-j} acting on P. Only r=2 has radial and spectral terms.
  for (auto &term : P) {
    int k = term.first.first, d = term.first.second;
    const Poly &p = term.second;
    source(get(out, m, k, d), m, j, p, 2 * k);
    if (m - j != 2)
      continue;
    add(get(out, m, k + 1, d), 2, p);
    add(get(out, m, k, d + 2), 1, p);
    auto &a = get(out, m, k, d + 1);
    // (l+alpha)(l+alpha+7), then -(l+alpha+4) times x^2+y^2.
    for (int b = j % 2; b < int(p.size()); b += 2)
      for (int i = 0; i <= b; i++) {
        const auto &v = p[b][i];
        add(a[b][i], b + 4 * k + 15 - 3 * j, v);
        add(a[b + 2][i], -1, v);
        add(a[b + 2][i + 2], -1, v);
      }
  }
}
inline Jet graph_step(const Branches &B, const vector<Jet> &G, int m, Response &projection) {
  Jet b;
  for (int j = 0; j < m; j++)
    insert_negative(b, m, j, G[j]);
  for (auto it = b.begin(); it != b.end();) {
    auto &p = it->second;
    auto r = solve(p, m);
    if (m % 2)
      assert(r.empty());
    else {
      auto x = B.split(r);
      assert(B.join(x) == r);
      for (auto &t : x)
        t = -t;
      projection[it->first] = x;
      // The diagonal integral must also be averaged under the
      // transverse group. After grade zero this is exactly projection
      // to the three invariant seed directions, not the raw mean.
      auto v = B.join(B.split(B.mean(p)));
      add(p[0][0], -1, v);
      assert(B.join(B.split(B.mean(p))).empty());
    }
    if (nnz(p) == 0)
      it = b.erase(it);
    else
      ++it;
  }
  return b;
}
inline vector<Jet> graph(const Branches &B, int branch, int N, bool emit = true) {
  vector<Jet> G(1);
  G[0][{0, 0}] = Poly{Form{B.v.at(branch)}};
  for (int m = 1; m <= N; m++) {
    Response V;
    auto p = graph_step(B, G, m, V);
    if (emit && !(m % 2)) {
      for (auto &[pow, x] : V)
        for (int k = 0; k < 3; k++)
          if (x[k] != 0)
            cout << branch << " " << k << " " << (m / 2 - 1) << " " << pow.first << " "
                 << pow.second << " " << x[k] << endl;
    }
    if (m == 2) {
      assert((V[{0, 0}][branch] == 2 * branch * (2 * branch + 7)));
      assert((V[{0, 1}][branch] == -7));
      assert((V[{0, 2}][branch] == -1));
      assert((V[{1, 0}][branch] == -2));
    }
    cerr << "graph branch " << branch << " m " << m << " polynomial terms " << p.size()
         << " support " << count(p) << " states " << space.size() << " edges " << space.tape.size()
         << endl;
    G.emplace_back(std::move(p));
  }
  return G;
}
} // namespace diagonal
