// An independent small-window traversal with explicit columns and rows.
// Does not use suffix tables or the rank functions to evaluate a path.
#include "window.hpp"
#include <map>
#include <random>

namespace {
constexpr int W = 5;
using State = array<int, W + 1>;
using Columns = array<int, W + 3>;
map<State, int> indices;
vector<U> v;
int answer(State out, int q) {
  for (int j = 1; j < W; j++)
    if (out[j] == 1 && out[j + 1] == 2)
      out[j] = 0;
  assert(out[0] == 2);
  return v.at(indices.at(out)) + M * q;
}
int mean(int a, int b) { return (a + b + 1) / 2; }
int walk(Columns c, int x, int y, bool even, State out, int q) {
  if (x > W + 2 || y > W)
    return answer(out, q);
  if (even) {
    if (q && c[x] == 2) {
      q = 0;
      y = 0;
      out.fill(0);
    }
    int z = c[x];
    if (q)
      z = z == 1 ? 2 : (x > 0 && c[x - 1] == 1 ? 1 : 0);
    out[y] = max(out[y], z);
  }
  int horizontal = walk(c, x + 1, y, !even, out, q);
  int last = x + W - y;
  if (last < W + 2) {
    for (int j = last + 1; j <= W + 2; j++)
      c[j] = 0;
    if (c[last] == 2)
      c[last + 1] = 1;
  }
  return mean(horizontal, walk(c, x, y + 1, !even, out, q));
}
int seek(const Columns &c, int x, bool even) {
  assert(x <= W);
  if (c[x] == 2) {
    int a = walk(c, x, 0, true, {}, 0);
    if (even)
      return a;
    return mean(a, seek(c, x + 1, true));
  }
  int a = seek(c, x + 1, even), b = seek(c, x + 1, !even);
  return (a + 2 * b + 2) / 3;
}
int direct(const State &i) {
  Columns c{};
  for (int j = 0; j <= W; j++) {
    if (i[j] == 2)
      c[j] = 2;
    if (i[j])
      c[j + 1] = 1;
  }
  bool pair = false;
  for (int x = 0; x < W; x++)
    if (c[x] == 2 && c[x + 1] == 2)
      pair = true;
  int r = walk(c, 0, 0, true, {}, 0);
  int z = pair ? seek(c, 1, true) : walk(c, 1, 0, true, {}, 1);
  return mean(r, mean(r, z));
}
} // namespace
int main() {
  DP dp(W);
  for (int mask = 0; mask < (1 << (2 * W)); mask++) {
    State s{2};
    bool valid = true;
    for (int j = 1; j <= W; j++) {
      int d = (mask >> (2 * j - 2)) & 3;
      if (d == 3 || (d == 2 && s[j - 1] == 1))
        valid = false;
      s[j] = d;
    }
    if (valid) {
      int index = int(indices.size());
      indices.emplace(s, index);
      assert(dp.raw.rank(mask) == index);
      assert(dp.raw.unrank(index, W) == U(mask));
    }
  }
  assert(int(indices.size()) == dp.sz);
  v.resize(dp.sz);
  mt19937 gen(619);
  int checks = 0;
  for (int test = 0; test < 4; test++) {
    for (U &x : v)
      x = test ? gen() % (2 * BASE) : 0;
    auto values = dp.apply(v);
    for (const auto &item : indices) {
      assert(direct(item.first) == int(values[item.second]));
      ++checks;
    }
  }
  cout << checks << " direct comparisons passed at W=" << W << endl;
}
