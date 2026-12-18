// Primitive spin columns at static order through seven.
// Each scalar differential factor is applied later. Emit upper Gram entries
// only within parity classes, the only ones seen by the polynomial integrals.
#include "contact_static.hpp"
#include <tuple>
using namespace diagonal;
struct Label {
  int j, d, k, o;
  int parity() const {
    bool dx = o == 3 || o == 8;
    bool dy = o == 4 || o == 9;
    return 2 * ((j + dx + dy) & 1) + ((k + dy) & 1);
  }
};
struct Col {
  Label t;
  Vec v;
};
using Group = vector<Col>;
size_t size(const vector<Col> &g) {
  size_t k = 0;
  for (auto &c : g)
    k += c.v.size();
  return k;
}
array<Group, 4> gather(const Wave &q, const Wave &dw) {
  array<Group, 4> groups;
  auto insert = [&](int j, int d, int k, int o, Vec x) {
    if (x.empty())
      return;
    Label t{j, d, k, o};
    groups[t.parity()].push_back({t, std::move(x)});
  };
  for (int j = 0; j < int(dw.size()); j++) {
    for (int d = j % 2; d < int(dw[j].size()); d += 2)
      for (int k = 0; k <= d; k++)
        insert(j, d, k, 10, dw[j][d][k]);
  }
  for (int j = 0; j < int(q.size()); j++) {
    for (int d = j % 2; d < int(q[j].size()); d += 2) {
      auto &p = q[j][d];
      auto f = delta(p);
      for (int k = 0; k <= d - 2; k++)
        insert(j, d - 2, k, 2, std::move(f[k]));
      for (int k = 0; k <= d; k++) {
        auto &v = p[k];
        if (v.empty())
          continue;
        insert(j, d, k, 0, v);
        Vec h;
        for (auto [id, x] : v)
          if (space.fast[id] + d)
            h.emplace_back(id, (space.fast[id] + d) * x);
        insert(j, d, k, 1, std::move(h));
        insert(j, d, k, 3, map(LX, v));
        insert(j, d, k, 4, map(LY, v));
        insert(j, d, k, 5, map(KZ, v));
        insert(j, d, k, 6, tilt(0, v) + v);
        insert(j, d, k, 7, tilt(1, v) + v);
        insert(j, d, k, 8, twist(0, v));
        insert(j, d, k, 9, twist(1, v));
      }
    }
    cerr << "columns j " << j << " states " << space.size() << " actions " << space.tape.size()
         << " groups";
    for (auto &g : groups)
      cerr << " " << g.size() << "/" << size(g);
    cerr << endl;
  }
  return groups;
}
void clear_spin() {
  space.tape.clear();
  space.ptr.clear();
  space.ptr.shrink_to_fit();
  space.ix.clear();
}
void gram(const Branches &b, Group &g, int par, bool first_ten_only = false) {
  int n = int(g.size());
  vector<int> first(space.size() + 1);
  for (auto &c : g)
    for (auto [id, x] : c.v)
      first[id + 1]++;
  for (int j = 0; j < space.size(); j++)
    first[j + 1] += first[j];
  assert(size_t(first.back()) == size(g));
  vector<pair<int, F>> t(first.back());
  auto next = first;
  for (int j = 0; j < n; j++) {
    auto &c = g[j];
    auto l = c.t;
    assert(l.parity() == par);
    cout << "C " << par << " " << j << " " << l.j << " " << l.d << " " << l.k << " " << l.o << "\n";
    for (auto [id, x] : c.v)
      t[next[id]++] = {j, x};
    c.v.clear();
    c.v.shrink_to_fit();
  }
  vector<F> dot(n * n);
  i64 work = 0;
  for (int h = 0; h < space.size(); h++) {
    int e = first[h + 1];
    assert(next[h] == e);
    if (first[h] == e)
      continue;
    for (int a = first[h]; a < e; a++) {
      if (first_ten_only && g[t[a].first].t.o != 10)
        break;
      F x = t[a].second * space.mult[h];
      F *s = &dot[t[a].first * n];
      work += e - a;
      for (int k = a; k < e; k++)
        s[t[k].first] += x * t[k].second;
    }
  }
  F scale = b.norm[2].inv();
  int nn = 0;
  for (int i = 0; i < n; i++)
    for (int j = i; j < n; j++) {
      F x = dot[i * n + j] * scale;
      if (x != 0) {
        cout << "G " << par << " " << i << " " << j << " " << x << "\n";
        nn++;
      }
    }
  cerr << "gram parity " << par << " nonzero " << nn << " madd " << work << endl;
}
int main(int argc, char **argv) {
  prime = argc > 1 ? std::stoi(argv[1]) : 1073741789;
  Branches b;
  auto [w, dw] = static44(b);
  auto q = det_power(w, -F(5) / 2, 7);
  w.clear();
  auto g = gather(q, dw);
  q.clear();
  dw.clear();
  clear_spin();
  for (int p = 0; p < 4; p++)
    gram(b, g[p], p);
}
