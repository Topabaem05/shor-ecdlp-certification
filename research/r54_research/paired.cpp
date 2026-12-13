// Simulator for the fixed classroom experiment. The ranker sees only the
// observed rows and calibration. The exploratory width filter also sees E(0)
// and the public table.
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <string>
using namespace std;
struct Random {
  uint64_t x;
  uint64_t next() {
    uint64_t z = (x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }
  double u() { return (next() >> 11) * 0x1.0p-53; }
};
// Only ten low bits can participate in the score because allowed periods have
// zero top bit.
struct Channel {
  double p[2][11], bias[1024];
  void init() {
    for (int k = 0; k < 1024; k++) {
      bias[k] = 1;
      for (int i = 0; i < 10; i++)
        if ((k >> i) & 1)
          bias[k] *= (p[1][i] - p[0][i]);
    }
  }
  pair<int, int> classify(const int *input, int n, const int *table,
                          int e0) const {
    int h[1024];
    copy(input, input + 1024, h);
    for (int b = 1; b < 1024; b *= 2)
      for (int j = 0; j < 1024; j += 2 * b)
        for (int l = j; l < j + b; l++) {
          int u = h[l], v = h[l + b];
          h[l] = u + v;
          h[l + b] = u - v;
        }
    double best = -1e9;
    int pred = 0, filtered = 0;
    double best2 = -1e9;
    for (int k = 1; k < 1024; k++) {
      double z = h[k] - n * bias[k];
      if (z > best2 && (e0 ^ table[k]) < 1024) {
        best2 = z;
        filtered = k;
      }
      if (z > best) {
        best = z;
        pred = k;
      }
    }
    assert(pred && filtered);
    return {pred, filtered};
  }
};
int main(int argc, char **argv) {
  bool fresh = argc == 2 && string(argv[1]) == "--fresh";
  assert(argc == 1 || fresh);
  string dir = fresh ? "out/fresh/" : "out/";
  ifstream in(dir + "model.txt");
  ofstream res(dir + "paired.csv"), checks(dir + "replay.txt");
  res << "power,key,epoch,arm,rate,n,correct,width\n";
  Channel channels[4];
  for (auto &c : channels) {
    for (auto &row : c.p)
      for (double &v : row)
        in >> v;
    c.init();
  }
  Random rng{fresh ? 54005ULL : 54002ULL};
  for (int setting = 0; setting < 448; setting++) {
    static int table[1024];
    if (setting % 64 == 0)
      for (int &u : table)
        in >> u;
    int power, id, a, b, e0;
    in >> power >> id >> a >> b >> e0;
    assert((e0 ^ table[a]) == b);
    assert(a > 0 && a < 1024);
    double signals[2][4];
    for (auto &arm : signals)
      for (auto &s : arm)
        in >> s;
    assert(in.good());
    for (int epoch = 0; epoch < 4; epoch++) {
      auto &c = channels[epoch];
      int correct[2][4][2] = {}, bonus[2][4][2] = {};
      for (int rep = 0; rep < 64; rep++) {
        int uniform[256], even[256];
        double draw[256];
        for (int i = 0; i < 256; i++) {
          int y = rng.next() & 1023;
          int alt = y ^ (__builtin_parity(a & y) ? (a & -a) : 0);
          draw[i] = rng.u();
          uniform[i] = y;
          even[i] = alt;
          for (int j = 0; j < 10; j++) {
            double u = rng.u();
            if (u < c.p[(y >> j) & 1][j])
              uniform[i] ^= 1 << j;
            if (u < c.p[(alt >> j) & 1][j])
              even[i] ^= 1 << j;
          }
        }
        for (int arm = 0; arm < 2; arm++)
          for (int r = 0; r < 4; r++) {
            int h[1024] = {};
            for (int i = 0; i < 256; i++) {
              h[draw[i] < signals[arm][r] ? even[i] : uniform[i]]++;
              if (i == 63 || i == 255) {
                auto [p, q] = c.classify(h, i + 1, table, e0);
                int second = e0 ^ table[p], second2 = e0 ^ table[q];
                correct[arm][r][i == 255] += (p == a && second == b);
                bonus[arm][r][i == 255] += (q == a && second2 == b);
                if (epoch == setting % 4 && rep == 0 && r == 2 && i == 63) {
                  checks << setting << " " << epoch << " " << arm << " " << p
                         << " " << q;
                  for (int j = 0; j < 1024; j++)
                    for (int l = 0; l < h[j]; l++)
                      checks << " " << j;
                  checks << "\n";
                }
              }
            }
          }
      }
      for (int arm = 0; arm < 2; arm++)
        for (int r = 0; r < 4; r++)
          for (int k = 0; k < 2; k++)
            res << power << "," << id << "," << epoch << "," << arm << "," << r
                << "," << (k ? 256 : 64) << "," << correct[arm][r][k] << ","
                << bonus[arm][r][k] << "\n";
    }
  }
}
