// Static column on the fourth harmonic, normalized by B.norm[2].
// The derivative is the variation in its incoming Mellin degree at E=0.
#pragma once
#include "pencil_pair.hpp"
#include "calibrate.hpp"
namespace diagonal {
using Support = std::array<F, 3>;
inline Support slow_value(int n, bool derivative) {
  assert(n >= 0 && n <= 3);
  if (derivative) {
    assert(n <= 2);
    if (n == 1)
      return {0, 0, -1};
    if (n == 2)
      return {0, 0, -F(29) / 2};
    return {};
  }
  switch (n) {
  case 0:
    return {0, 0, 1};
  case 1:
    return {0, 0, -15};
  case 2:
    return {0, -F(2430) / 143, -F(53) / 26};
  default:
    return {0, -F(19035) / 52, -F(73159) / 26};
  }
}
inline std::array<Wave, 2> static44(const Branches &B, int N = 7) {
  Wave w = zeros(N), dw = zeros(4);
  w[0][0][0] = B.v[2];
  for (int m = 1; m <= N; m++) {
    auto &b = w[m];
    for (int j = 0; j < m; j++) {
      source(b, m, j, w[j], 4);
      if (m > 4)
        continue;
      source(dw[m], m, j, dw[j], 4);
      if (m - j == 2) {
        for (int d = j % 2; d < int(w[j].size()); d += 2)
          for (int k = 0; k <= d; k++) {
            auto &v = w[j][d][k];
            add(dw[m][d][k], d + 23 - 3 * j, v);
            raise(dw[m], d, k, -1, v);
          }
      }
    }
    auto z = solve(b, m);
    assert(z.empty());
    if (m <= 4) {
      auto dz = solve(dw[m], m);
      assert(B.join(B.split(dz)) == dz);
    }
    if (m % 2 == 0)
      for (int a = 0; a <= (m <= 4); a++) {
        auto &p = a ? dw[m] : w[m];
        add(p[0][0], -1, B.join(B.split(B.mean(p))));
        auto x = slow_value(m / 2, a);
        add(p[0][0], 1, B.join(x));
        assert(B.split(B.mean(p)) == x);
      }
    cerr << "static m " << m << " nnz " << nnz(w[m]) << " states " << space.size() << " actions "
         << space.tape.size() << endl;
  }
  return {std::move(w), std::move(dw)};
}
} // namespace diagonal
