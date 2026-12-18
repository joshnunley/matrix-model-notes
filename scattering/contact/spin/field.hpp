// C++17 arithmetic at a user-selected 30-bit prime and sparse spin columns.
#pragma once
#include "reduced_spin.hpp"
namespace diagonal {
inline int prime = 1000000007;
struct F {
  int a;
  F() : a(0) {}
  F(i64 n) {
    n %= prime;
    a = int(n < 0 ? n + prime : n);
  }
  static F canon(int n) {
    F x;
    x.a = n;
    return x;
  }
  F operator-() const { return canon(a ? prime - a : 0); }
  friend F operator+(F x, F y) {
    int t = x.a + y.a;
    return canon(t >= prime ? t - prime : t);
  }
  friend F operator-(F x, F y) {
    int t = x.a - y.a;
    return canon(t < 0 ? t + prime : t);
  }
  friend F operator*(F x, F y) { return canon(int(i64(x.a) * y.a % prime)); }
  friend bool operator==(F x, F y) { return x.a == y.a; }
  friend bool operator!=(F x, F y) { return x.a != y.a; }
  F &operator+=(F x) { return *this = *this + x; }
  F &operator-=(F x) { return *this = *this - x; }
  F &operator*=(F x) { return *this = *this * x; }
  F pow(int k) const {
    F r = 1, x = *this;
    while (k > 0) {
      if (k & 1)
        r *= x;
      x *= x;
      k >>= 1;
    }
    return r;
  }
  F inv() const {
    assert(a);
    F y = pow(prime - 2);
    assert(y * (*this) == 1);
    return y;
  }
  friend F operator/(F x, F y) { return x * y.inv(); }
  friend std::ostream &operator<<(std::ostream &s, F x) { return s << x.a; }
};

using Vec = vector<pair<int, F>>;
inline Space space;
inline Vec vacuum() {
  return {{space.index({9, 9, 9, 9}), 1},
          {space.index({25, 25, 41, 41}), -1},
          {space.index({57, 57, 57, 57}), 1}};
}
inline F dot(const Vec &l, const Vec &r) {
  auto i = l.begin(), j = r.begin();
  F s = 0;
  while (i != l.end() && j != r.end()) {
    if (i->first < j->first) {
      ++i;
      continue;
    }
    if (j->first < i->first) {
      ++j;
      continue;
    }
    s += i->second * j->second * space.mult[i->first];
    ++i;
    ++j;
  }
  return s;
}
inline Vec operator*(F a, const Vec &x) {
  if (a == 0)
    return {};
  Vec y = x;
  for (auto &p : y)
    p.second *= a;
  return y;
}
inline Vec combine(const Vec &l, F a, const Vec &r) {
  if (a == 0 || r.empty())
    return l;
  Vec y;
  y.reserve(l.size() + r.size());
  auto i = l.begin(), j = r.begin();
  while (i != l.end() || j != r.end()) {
    if (j == r.end() || (i != l.end() && i->first < j->first)) {
      y.push_back(*i++);
      continue;
    }
    if (i == l.end() || j->first < i->first) {
      y.emplace_back(j->first, a * j->second);
      ++j;
      continue;
    }
    F x = i->second + a * j->second;
    if (x != 0)
      y.emplace_back(i->first, x);
    ++i;
    ++j;
  }
  return y;
}
inline Vec operator+(const Vec &l, const Vec &r) { return combine(l, 1, r); }
inline Vec operator-(const Vec &l, const Vec &r) { return combine(l, -1, r); }
inline void add(Vec &l, F a, const Vec &r) {
  if (!r.empty() && a != 0)
    l = combine(l, a, r);
}
inline Vec map(Op o, const Vec &r) {
  static vector<i64> tmp(2062274);
  static vector<int> mark(2062274);
  static int time = 0;
  time++;
  vector<int> keys;
  for (auto [k, a] : r) {
    for (auto [j, c] : space.edges(k, o)) {
      if (mark[j] != time) {
        mark[j] = time;
        keys.push_back(j);
        tmp[j] = 0;
      }
      tmp[j] += i64(c) * a.a;
    }
  }
  std::sort(keys.begin(), keys.end());
  Vec y;
  y.reserve(keys.size());
  for (int i : keys)
    if (F x = tmp[i]; x != 0)
      y.emplace_back(i, x);
  return y;
}
inline Vec sq(Op o, const Vec &r) { return map(o, map(o, r)); }
// S along xz,yz, G along xz,yz. S^2+G^2 and sqrt(2) S G.
inline Vec tilt(int a, const Vec &r) {
  return a == 0 ? (F(1) / 4) * sq(TX, r) + (F(1) / 2) * sq(A, r)
                : (-F(1) / 4) * sq(TY, r) - (F(1) / 2) * sq(B, r);
}
inline Vec twist(int a, const Vec &r) {
  return a == 0 ? (F(1) / 2) * map(TX, map(A, r)) : (-F(1) / 2) * map(TY, map(B, r));
}
inline Vec Z2(const Vec &r) { return (-F(1) / 2) * map(KZ, r) - tilt(0, r) - tilt(1, r); }
inline Vec grade(int n, const Vec &x) {
  Vec y;
  for (auto p : x)
    if (space.fast[p.first] == n)
      y.push_back(p);
  return y;
}
inline void spin_audit() {
  Vec v = vacuum();
  assert(dot(v, v) == 8 && grade(0, v) == v);
  for (Op o : {T, C, KX, KY})
    assert(map(o, v).empty());
  for (int i = 0; i <= 1; i++) {
    Vec w = map(i ? LY : LX, v), z = map(i ? B : A, v);
    assert(dot(v, tilt(i, v)) == -66);
    assert(dot(z, z) == 64);
    assert(grade(1, w) == w && dot(w, w) == 64);
    assert(dot(w, Z2(w)) == 8 * 73 * 4);
    assert(dot(w, twist(i, v)) == 8 * 5);
  }
  Vec z = Z2(v);
  assert(grade(0, z) == 42 * v);
  assert(dot(grade(2, z), z) == 8 * 16 * 4);
  assert(dot(grade(4, z), z) == 8 * 28 * 4);
  Vec w = map(LX, v) + 2 * map(LY, v);
  Vec w2 = map(LX, w) + 2 * map(LY, w);
  assert(dot(grade(0, w2), w2) == 8 * 4 * (16 * 25 + 16 * 4));
  assert(dot(grade(2, w2), w2) == 8 * 4 * (30 * 25 + 8 * 4));
  assert(dot(grade(2, w2), z) == -8 * 4 * 17 * 5 / 2);
  cerr << "Second Clifford representation agrees on spin contractions." << endl;
}
} // namespace diagonal
