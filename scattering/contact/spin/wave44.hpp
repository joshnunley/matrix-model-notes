// Degree-four incoming data in the 44, plus the two lower branches.
#pragma once
#include "diagonal.hpp"
namespace diagonal {
Vec tensor_pair() {
  // Product of the two axial singlets of Spin(8) inside the two 44s.
  std::map<int, F> data;
  vector<pair<Row, int>> choices = {{{0, 0, 0, 0}, 1}, {{3, 3, 3, 3}, 1}};
  Row m{1, 1, 2, 2};
  do {
    choices.push_back({m, -1});
  } while (std::next_permutation(m.begin(), m.end()));
  for (auto a : choices)
    for (auto b : choices) {
      Row k;
      for (int i = 0; i < 4; i++)
        k[i] = 9 + 16 * a.first[i] + 64 * b.first[i];
      int j = space.index(k);
      F x = a.second * b.second;
      if (data.count(j))
        assert(data[j] == x);
      else
        data.emplace(j, x);
    }
  Vec v(data.begin(), data.end());
  assert(dot(v, v) == 64);
  for (Op o : {T, C, KX, KY})
    assert(map(o, v).empty());
  return v;
}
Vec partial(const Vec &v) { return grade(0, Z2(v)) - 24 * v; }
std::array<Vec, 3> seeds() {
  Vec v = tensor_pair();
  auto t = partial(v), u = partial(t);
  std::array<Vec, 3> z;
  z[2] = (F(1) / (44 * 26)) * (u - 18 * t);
  z[1] = (F(1) / 18) * (t - 44 * z[2]);
  z[0] = v - z[1] - z[2];
  for (int j = 0; j < 3; j++) {
    auto &w = z[j];
    assert(partial(w) == (2 * j * (2 * j + 7)) * w);
    assert(dot(w, w) != 0);
    for (auto op : {T, C, KX, KY})
      assert(map(op, w).empty());
    for (int k = 0; k < j; k++)
      assert(dot(w, z[k]) == 0);
    cerr << "seed l=" << 2 * j << " support " << w.size() << " norm2 " << dot(w, w) << endl;
  }
  assert(dot(z[0], z[0]) == F(64) / 44);
  // F_X = 4 P4 ((n n^t-I/9) x (n n^t-I/9)) applied to X.
  assert(F(16) * dot(z[2], z[2]) * 64 / (81 * 64 * 44) == F(320) / 1573);
  return z;
}
} // namespace diagonal
