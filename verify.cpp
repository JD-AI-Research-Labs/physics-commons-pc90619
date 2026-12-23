// Compile as C++17 with assertions enabled.
#include "window.hpp"

int main() {
  constexpr int W = 17;
  DP solver(W);
  assert(solver.sz == 14930352);
  vector<U> V(solver.sz, BASE);
  cout << "states " << solver.sz << "  scale " << M << endl;
  for (int step = 1; step <= 20; step++) {
    vector<U> bound = solver.apply(V);
    int upper = -int(2 * BASE);
    for (int i = 0; i < solver.sz; i++) {
      assert(bound[i] <= 17 * M);
      upper = max(upper, int(bound[i]) - int(V[i]));
    }
    cout << "pass " << step << "  largest rounded residual " << upper << endl;
    if (step == 20) {
      auto r = minmax_element(V.begin(), V.end());
      cout << "potential range " << *r.first << ' ' << *r.second << endl;
      if (upper > 1674182 || int64_t(upper) * 10 >= M)
        return 1;
      cout << "PASS" << endl;
      return 0;
    }
    // Propose the next potential by relative value iteration.
    // The certificate is the final inequality for the proposed vector.
    for (int i = 0; i < solver.sz; i++) {
      int v = int(BASE) + int(bound[i]) - int(bound[0]);
      assert(v >= 0 && v <= int(2 * BASE));
      V[i] = U(v);
    }
  }
  return 1;
}
