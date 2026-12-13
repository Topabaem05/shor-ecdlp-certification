// Independent fault-event simulation on fixed synthetic fixtures.
// No predicted visibility, probabilities of recovery, or analytic counts are
// read.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>
using namespace std;
struct RNG {
  uint64_t s = 55002;
  uint64_t next() {
    uint64_t z = (s += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  double open() { return ((next() >> 12) + 0.5) * 0x1.0p-52; }
};
using Event = array<uint64_t, 32>;
struct History {
  vector<Event> events[2];
  void append(int wire, const array<int, 2048> &state) {
    Event e = {};
    for (int x = 0; x < 2048; x++)
      e[x >> 6] |= uint64_t((state[x] >> wire) & 1) << (x & 63);
    events[wire >= 11].push_back(e);
  }
  int signbit(RNG &rng, int x, int y, double *recip) {
    int z = 0;
    for (int g = 0; g < 2; g++) {
      auto &seq = events[g];
      for (size_t j = 0;; ++j) {
        j += size_t(log(rng.open()) * recip[g]);
        if (j >= seq.size())
          break;
        auto &e = seq[j];
        z ^= ((e[x >> 6] >> (x & 63)) ^ (e[y >> 6] >> (y & 63))) & 1;
      }
    }
    return z;
  }
};
int classify(array<int, 1024> &f) {
  for (int b = 1; b < 1024; b *= 2)
    for (int j = 0; j < 1024; j += 2 * b)
      for (int k = j; k < j + b; k++) {
        int u = f[k], v = f[k + b];
        f[k] = u + v;
        f[k + b] = u - v;
      }
  return int(max_element(f.begin() + 1, f.end()) - f.begin());
}
int main(int argc, char **argv) {
  bool rep = argc == 2 && string(argv[1]) == "--replicate";
  assert(argc == 1 || rep);
  int nmask = rep ? 144 : 24;
  ifstream in(rep ? "tmp/replica.txt" : "tmp/jobs.txt");
  ofstream out(rep ? "out/replica.csv" : "out/reference.csv");
  assert(in && out);
  out << "case,mask,profile,ni,no,hits,parity_sign_sum\n";
  RNG rng;
  if (rep)
    rng.s = 55005;
  for (int z = 0; z < (rep ? 12 : 30) * nmask; z++) {
    int idx, a;
    in >> idx >> a;
    assert(in && a > 0 && a < 1024 && idx == (rep ? 18 : 0) + z / nmask);
    array<int, 2048> state;
    for (int x = 0; x < 2048; x++)
      state[x] = x;
    History circuit;
    for (int pass = 0; pass < 2; pass++) {
      if (pass)
        for (int &x : state)
          x ^= a;
      int n;
      in >> n;
      for (int i = 0; i < n; i++) {
        int u, v, w;
        in >> u >> v >> w;
        assert(in && w >= 11 && w < 22 && u >= 0 && u < 22 && v >= 0 && v < 22);
        for (int &x : state)
          x ^= (((x >> u) & (x >> v)) & 1) << w;
        circuit.append(u, state);
        if (u != v)
          circuit.append(v, state);
        circuit.append(w, state);
      }
    }
    int ni = circuit.events[0].size(), no = circuit.events[1].size();
    for (int p = 0; p < 3; p++) {
      double share = p == 0 ? double(ni) / (ni + no) : (p == 1 ? .8 : .2);
      double recip[2] = {1 / log1p(-.001 * (ni + no) * share / ni),
                         1 / log1p(-.001 * (ni + no) * (1 - share) / no)};
      int hits = 0, total = 0;
      for (int t = 0; t < 256; t++) {
        array<int, 1024> f = {};
        for (int shot = 0; shot < 128; shot++) {
          int x = rng.next() & 2047;
          int bit = circuit.signbit(rng, x, x ^ a, recip);
          int y = rng.next() & 1023;
          if (__builtin_parity(a & y) != bit)
            y ^= (a & -a);
          for (int b = 0; b < 10; b++)
            if (rng.open() < .01)
              y ^= 1 << b;
          total += 1 - 2 * __builtin_parity(y & a);
          f[y]++;
        }
        hits += classify(f) == a;
      }
      out << idx << "," << a << "," << p << "," << ni << "," << no << ","
          << hits << "," << total << "\n";
    }
  }
}
