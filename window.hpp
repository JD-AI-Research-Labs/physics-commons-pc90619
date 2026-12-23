#pragma once
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <vector>
#ifdef NDEBUG
#error Enable assertions when verifying the certificate.
#endif

using namespace std;
using code_t = uint64_t;
using U = uint32_t;
struct Pair {
  U e, o;
};
constexpr U M = 1 << 24, BASE = 8 * M;
static_assert(std::numeric_limits<int>::max() >= 2147483647);
// Input potentials are between 0 and 16M. Every intermediate expectation
// lies between 0 and 17M, including the possible loss of one.
// av and third round upward in integer units.

inline U av(U a, U b) { return (a + b + 1) >> 1; }
inline U third(U a, U b) { return (a + 2 * b + 2) / 3; }

struct Lang {
  // Raw digits 0=absent, 1=weak, 2=strong. Column digits 0=absent, 1=one,
  // 2=zero. Kind 0 raw: forbid 12. Kind 1 column: forbid 20. Kind 2: forbid 20
  // and 22.
  int kind;
  array<array<int, 4>, 20> off{};
  // off[n][d] counts length-n ordinary words with last digit below d.
  // Digits are packed least significant first, in increasing position.
  Lang(int k) : kind(k) {
    off[0][3] = 1;
    for (int n = 1; n < 20; n++) {
      int sz = count(n - 1);
      for (int a = 0; a < 3; a++) {
        int v = sz;
        if (n > 1) {
          if (k == 0 && a == 2)
            v -= off[n - 1][2] - off[n - 1][1];
          if (k >= 1 && a == 0)
            v = off[n - 1][2];
          if (k == 2 && a == 2)
            v = off[n - 1][2];
        }
        off[n][a + 1] = off[n][a] + v;
      }
    }
  }
  int count(int n) const { return off[n][3]; }
  int ext(int n) const {
    return count(n) + (kind == 2 && n ? count(n - 1) : 0);
  }
  code_t unrank(int idx, int n) const {
    code_t c = 0;
    for (; n > 0; n--) {
      int a = (idx >= off[n][1]) + (idx >= off[n][2]);
      c = c * 4 + a;
      idx -= off[n][a];
      if (kind == 0 && a == 2 && n > 1 && idx >= off[n - 1][1])
        idx += off[n - 1][2] - off[n - 1][1];
    }
    assert(idx == 0);
    return c;
  }
  int rank(code_t c) const {
    int idx = 0;
    for (int i = 1; c; i++, c >>= 2) {
      int a = c & 3;
      if (kind == 0 && a == 2 && i > 1 && idx >= off[i - 1][2])
        idx -= off[i - 1][2] - off[i - 1][1];
      idx += off[i][a];
    }
    return idx;
  }
  // Thin suffixes interleave an extra flagged copy of each leading zero.
  // It comes immediately after that ordinary word.
  int auxiliary(code_t c) const {
    return rank(c) + (kind == 2 ? rank(c >> 2) + int(bool(c & 3)) : 0);
  }
  // Rank decrement upon deleting the highest digit a.
  int shift(int n, int a) const {
    return off[n][a] + (kind == 2 && n > 1 ? off[n - 1][a] : 0);
  }
};

struct DP {
  const Lang raw{0}, all{1}, thin{2};
  int W;
  int sz;
  vector<U> root;
  vector<uint32_t> rawIdx; // raw rank for suffix without first c0
  DP(int w) : W(w), sz(raw.count(w)), root(sz), rawIdx(all.off[w + 1][2]) {
    // Enumerate columns 1..W+1, the leading 2 at position zero implicit.
    // Position j is strong if its column is 2. Otherwise it is weak
    // precisely when column j+1 is 1.
    assert(2 <= W && W <= 17);
    int num = 0;
    vector<bool> seen(sz);
    for (int j = 0; j < int(rawIdx.size()); j++) {
      code_t c = all.unrank(j, W + 1);
      if (!(c & 3))
        continue;
      code_t w = 0;
      for (int i = 0; i < W; i++) {
        int d = ((c >> (2 * i)) & 3) == 2 ? 2 : ((c >> (2 * i + 2)) & 3) == 1;
        w |= code_t(d) << (2 * i);
      }
      rawIdx[j] = raw.rank(w);
      assert(rawIdx[j] < U(sz) && !seen[rawIdx[j]]);
      seen[rawIdx[j]] = true;
      num++;
    }
    assert(num == sz);
  }
  U anchored(code_t c) const {
    assert((c & 3) == 2);
    return root[rawIdx[all.rank(c >> 2)]];
  }
  // Canonically append a new digit, removing a weak predecessor
  // when the new digit is strong.
  int append(int prefix, int n, int d) const {
    int a = prefix + raw.off[n + 1][d];
    if (d == 2 && n > 0 && prefix >= raw.off[n][1])
      a -= raw.count(n - 1);
    return a;
  }

  // Q=false is the main scan after the first free offer.
  // Q=true is the tentative scan on a string without adjacent free columns.
  // P[b] stores the two conditional values at each suffix/prefix pair
  // when the current output row already has best offer b.
  template <bool Q>
  vector<Pair> row(int y, const vector<Pair> &next, const vector<U> &V) {
    const Lang &lang = Q ? thin : all;
    int m = W + 2 - y;
    int n = y - 1;
    int t = raw.count(n);
    int t1 = raw.count(n + 1);
    int s = lang.ext(m);
    size_t total = size_t(t) * s;
    vector<Pair> Y(total), Y0(total), Y1(total);
    Pair *P[3] = {Y.data(), Y1.data(), Y0.data()};
    // b=0 absent,1 weak,2 strong (larger is better).
    int h = 0;
    for (int a = 0; a < lang.count(m - 1); a++) {
      code_t tail = lang.unrank(a, m - 1);
      int top = (tail >> (2 * (m - 2))) & 3;
      code_t pad = tail + (code_t(top == 2) << (2 * (m - 1)));
      // A horizontal step drops the low digit. A last free column
      // permits one extra cost-one opportunity after clipping.
      int child = lang.auxiliary(pad);
      int base = lang.shift(m, top);
      int t0 = tail & 3;
      bool allow = t0 != 0 && (!Q || t0 != 2);
      for (int j = 0; j < (Q ? 3 : 2) + allow; j++, h++) {
        int d = (!Q || j == 0) ? j : (j == 1 ? 3 : j - 1);
        // 3 denotes a zero carrying the flag from a previous 1.
        bool special = Q && d == 3;
        int succ = child + (Q && d == 1 && t0 == 0);
        int val = Q ? (special ? 1 : (d == 1 ? 2 : 0)) : d;
        bool reset = Q && d == 2;
        U fixed = reset ? anchored((pad << 2) | 2) : 0;
        assert(h == lang.auxiliary((tail << 2) | (special ? 0 : d)) + special);
        assert(succ < h || !h);
        assert(h >= base && h - base < lang.ext(m - 1));
        size_t off = size_t(h) * t;
        size_t sh = size_t(succ) * t;
        size_t down = size_t(h - base) * t1;
        // On a vertical step finalize the current row and shorten the
        // suffix at the high end. On a horizontal step reuse an earlier row
        // in the same table. Either step reverses parity.
        for (int b = 0; b < 3; b++) {
          int r = max(b, val);
          for (int i = 0; i < t; i++) {
            int iv = append(i, n, b);
            int iw = append(i, n, r);
            if (!h) {
              // All remaining columns are empty and no flag survives.
              U z = V[iv] + (Q ? M : 0);
              P[b][off + i] = {z, z};
              continue;
            }
            U ve, vo;
            if (y < W) {
              ve = next[down + iv].e;
              vo = next[down + iw].o;
            } else {
              ve = V[iv] + (Q ? M : 0);
              vo = V[iw] + (Q ? M : 0);
            }
            U e = reset ? fixed : av(P[r][sh + i].o, vo);
            U o = av(P[b][sh + i].e, ve);
            P[b][off + i] = {e, o};
          }
        }
      }
    }
    assert(h == s);
    return Y;
  }

  // Row zero already has a strong offer. All suffixes here have at
  // most W+1 columns with the last one never free. The first call
  // includes the flagged predecessor case in the tentative scan.
  template <bool Q>
  vector<Pair> after(const vector<Pair> &next, const vector<U> &V) {
    const Lang &l = Q ? thin : all;
    vector<Pair> z(l.off[W + 1][2]), flag(Q ? z.size() : 0);
    U value = V[0] + (Q ? M : 0);
    z[0] = {value, value};
    if (Q)
      flag[0] = {av(value, next[1].o), av(value, next[1].e)};
    for (int i = 1; i < int(z.size()); i++) {
      code_t c = l.unrank(i, W + 1);
      int q = l.rank(c >> 2);
      Pair back = (Q && (c & 15) == 1) ? flag[q] : z[q];
      Pair down = next[l.auxiliary(c)];
      z[i].e = Q && (c & 3) == 2 ? anchored(c) : av(back.o, down.o);
      z[i].o = av(back.e, down.e);
      if (Q && !(c & 3)) {
        auto u = next[l.auxiliary(c) + 1];
        flag[i] = {av(back.o, u.o), av(back.e, u.e)};
      }
    }
    return z;
  }

  // Componentwise upper bound on E[M*q + V(next)].
  vector<U> apply(const vector<U> &V) {
    assert(V.size() == size_t(sz));
    for (U a : V)
      assert(a <= 2 * BASE);
    vector<Pair> Y;
    for (int y = W; y > 0; y--)
      Y = row<false>(y, Y, V);
    {
      // R at a confirmed free column. The first vertical step clips
      // the highest digit, the first horizontal step drops the first digit.
      auto Z = after<false>(Y, V);
      for (int i = 0; i < int(Z.size()); i++) {
        code_t s = all.unrank(i, W + 1);
        if (!(s & 3))
          continue;
        int k = all.rank(((s << 2) | 2) & ((code_t(1) << (2 * (W + 1))) - 1));
        root[rawIdx[i]] = av(Y[k].o, Z[i].o);
      }
    }
    Y.clear();
    for (int y = W; y > 0; y--)
      Y = row<true>(y, Y, V);
    auto Z = after<true>(Y, V);
    Y.clear();
    // z handles acquisition when an adjacent free pair guarantees
    // eventual success. z[0] is a dummy for the unreachable failure.
    vector<Pair> z(rawIdx.size());
    vector<U> out(sz);
    for (int i = 1; i < int(z.size()); i++) {
      code_t s = all.unrank(i, W + 1);
      int p = all.rank(s >> 2);
      int d = s & 3;
      if (d == 2) {
        U r = anchored(s);
        z[i] = {r, av(r, z[p].e)};
      } else
        z[i] = {third(z[p].e, z[p].o), third(z[p].o, z[p].e)};
      if (!d)
        continue;
      int h = rawIdx[i];
      code_t bits = ((s << 2) | 2) & 0xaaaaaaaaaaaaaaaauLL;
      bool adjacent = bits & (bits >> 2);
      // The fresh starting parity is fair. If it is odd, the first
      // step is equally likely to be vertical or horizontal.
      U ext = adjacent ? z[i].e : Z[thin.rank(s)].e;
      out[h] = av(root[h], av(root[h], ext));
    }
    return out;
  }
};
