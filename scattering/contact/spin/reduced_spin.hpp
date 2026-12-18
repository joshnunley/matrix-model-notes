// SU(4)-invariant tensor calculator at diagonal SU(2) matrices.
// Each of four exterior rows has six modes. Permutation symmetry and weight
// matching suffice for storage. The maps themselves preserve full invariance.
#pragma once
#include <array>
#include <algorithm>
#include <vector>
#include <utility>
#include <map>
#include <cassert>
#include <iostream>
#include <cstdint>
#include <unordered_map>
#include <stdexcept>
#include <cstdlib>
#include <string>
#include <deque>

namespace diagonal {
using std::array;
using std::cerr;
using std::cout;
using std::endl;
using std::pair;
using std::vector;
using i64 = int64_t;
using Row = array<int, 4>;
using Transition = vector<pair<int, int>>;

inline int pop(int m) { return __builtin_popcount(unsigned(m)); }
inline int sign(int m, int b) { return pop(m & ((1 << b) - 1)) & 1 ? -1 : 1; }
inline bool has(int m, int b) { return (m >> b) & 1; }
inline int code(Row m) {
  std::sort(m.begin(), m.end());
  return int((unsigned(m[0]) << 24) | (m[1] << 16) | (m[2] << 8) | m[3]);
}
inline int multiplicity(Row m) {
  int r = 24;
  for (int i = 1; i < 4; i++) {
    int count = 1;
    for (int j = 0; j < i; j++)
      count += (m[j] == m[i]);
    r /= count;
  }
  return r;
}
enum Op { LX, LY, TX, TY, T, A, B, C, KX, KY, KZ, OPS };
struct Space {
  vector<Row> words;
  vector<int> mult, fast;
  std::unordered_map<int, int> ix;
  // Two extra Clifford modes in each row realize an external Spin(9)
  // polarization, neutral for matrix color. Index only reachable words.
  static constexpr int modes = 8;
  vector<array<int, OPS>> ptr;
  std::deque<Transition> tape;
  int size() const { return int(words.size()); }
  int index(Row r) {
    std::sort(r.begin(), r.end());
    auto pos = ix.try_emplace(code(r), size());
    if (pos.second) {
      assert(size() < 2062274);
      words.push_back(r);
      mult.push_back(multiplicity(r));
      int f = 8;
      for (int j : r)
        f += pop(j & 6) - pop(j & 9);
      fast.push_back(f);
      ptr.push_back({});
    }
    return pos.first->second;
  }
  // One-body operators use d^dagger_u d_v. The imaginary i of TY,T,B,C
  // has been removed. The factors 2 for spatial and sqrt(2) for
  // tilted color rotations and Yukawas have been included.
  void linear(Row m, Op op, std::map<int, int> &out) {
    for (int a = 0; a < 4; a++) {
      int k = m[a];
      auto move = [&](int u, int v, int coef) {
        if (!has(k, v))
          return;
        int t = k ^ (1 << v);
        if (has(t, u))
          return;
        m[a] = t ^ (1 << u);
        out[index(m)] += coef * sign(k, v) * sign(t, u);
        m[a] = k;
      };
      for (int h = 0; h < 2; h++) {
        int z = 1 - 2 * h;
        if (op == TX || op == TY || op == T)
          for (int b = 0; b < modes; b += 2) {
            if (op == TX)
              move(b + 1 - h, b + h, z);
            if (op == TY)
              move(b + 1 - h, b + h, 1);
            if (op == T)
              move(b + h, b + h, -z);
          }
        for (int b : {0, 2}) {
          int e = b - 1;
          if (op == A) {
            move(b + h, 4 + h, 1);
            move(4 + h, b + h, -1);
          }
          if (op == B) {
            move(b + h, 4 + h, e);
            move(4 + h, b + h, e);
          }
          if (op == C)
            move(b + h, b + h, e);
          if (op == LX) {
            move(b + 1 - h, 4 + h, -e);
            move(4 + 1 - h, b + h, -e);
          }
          if (op == LY) {
            move(b + 1 - h, 4 + h, z);
            move(4 + 1 - h, b + h, -z);
          }
        }
      }
    }
  }
  // 2 sum_{lambda=1..6} S_{lambda i}^2, by the two Omega contractions.
  void spectator(Row m, Op op, std::map<int, int> &out) {
    int mate[modes], phase[modes];
    for (int i = 0; i < modes; i++) {
      mate[i] = (i < 4 ? i ^ 2 : i) ^ (op == KZ);
      phase[i] = (op == KX ? 1 - 2 * (i & 1) : (op == KY ? 1 : -1));
    }
    for (int rem = 0; rem < 2; rem++) {
      auto pairterm = [&](int a, int b, int c, int d, int factor, bool last_rem) {
        for (int i = 0; i < modes; i++) {
          int j = mate[i];
          if (has(m[a], i) != rem || has(m[b], j) != rem)
            continue;
          int s = phase[i] * sign(m[a], i) * sign(m[b], j) * factor;
          m[a] ^= 1 << i;
          m[b] ^= 1 << j;
          for (int h = 0; h < modes; h++) {
            int k = mate[h];
            if (has(m[c], h) != last_rem || has(m[d], k) != last_rem)
              continue;
            int g = phase[h] * sign(m[c], h) * sign(m[d], k);
            m[c] ^= 1 << h;
            m[d] ^= 1 << k;
            out[index(m)] += s * g;
            m[c] ^= 1 << h;
            m[d] ^= 1 << k;
          }
          m[a] ^= 1 << i;
          m[b] ^= 1 << j;
        }
      };
      for (int a = 0; a < 4; a++)
        for (int b = a + 1; b < 4; b++)
          pairterm(a, b, a, b, -1, !rem);
      int f = op == KY ? -2 : 2;
      pairterm(0, 1, 2, 3, f, rem);
      pairterm(0, 2, 1, 3, f, rem);
      pairterm(0, 3, 1, 2, f, rem);
    }
  }
  const Transition &edges(int k, Op op) {
    int id = ptr.at(k).at(op);
    if (id)
      return tape[id - 1];
    std::map<int, int> out;
    if (op < KX)
      linear(words[k], op, out);
    else
      spectator(words[k], op, out);
    int n = 0;
    for (const auto &p : out)
      n += p.second != 0;
    tape.emplace_back();
    Transition &v = tape.back();
    v.reserve(n);
    for (auto [j, x] : out)
      if (x) {
        int y = x * mult[k];
        assert(y % mult[j] == 0);
        v.emplace_back(j, y / mult[j]);
      }
    ptr[k][op] = int(tape.size());
    return v;
  }
};
} // namespace diagonal
