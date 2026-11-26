// Independent exact stabilizer-flag enumeration for a canonical nonzero
// collective-Pauli sector of the six-copy qutrit problem. Standard C++17,
// no dependencies. Run: c++ -O2 -std=c++17 verify_weyl_flags.cpp -o verify
// then run ./verify. The objective has units of 1/15120 Haar probability.
// All arithmetic in acceptance and optimization is exact.
//
// A rank-3 isotropic subspace L in F_3^8 leaves one logical qutrit. Its
// character lambda specifies the joint eigenvalues of its Weyl operators.
// For a fixed L the table is indexed by all 27 characters in basis order.
#include <algorithm>
#include <array>
#include <bitset>
#include <cassert>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
using namespace std;
using Coordinate = array<int, 4>;
using WeylVector = array<int, 8>;
using WeylBasis = vector<WeylVector>;
using Integers = vector<int>;
using Matrix = vector<Integers>;
using ScoreTable = map<WeylBasis, Integers>;
int power3(int n) {
  int x = 1;
  while (n-- > 0)
    x *= 3;
  return x;
}
int mod3(int x) { return (x % 3 + 3) % 3; }
Integers trits(int u, int n) {
  Integers v(n);
  for (int j = n - 1; j >= 0; j--) {
    v[j] = u % 3;
    u /= 3;
  }
  return v;
}
int dot4(Coordinate x, Coordinate y) {
  int sum = 0;
  for (int j = 0; j < 4; j++)
    sum += x[j] * y[j];
  return mod3(sum);
}
Coordinate toCoordinate(Integers w) { return {w[0], w[1], w[2], w[3]}; }
// Generate all k-dimensional subspaces of F_3^n once, by their unique RREF.
vector<Matrix> rrefSubspaces(int n, int k) {
  vector<Matrix> out;
  for (int mask = 0; mask < (1 << n); mask++)
    if (std::bitset<8>(mask).count() == static_cast<size_t>(k)) {
      Integers p;
      for (int j = 0; j < n; j++)
        if (mask >> j & 1)
          p.push_back(j);
      vector<pair<int, int>> free;
      Matrix b(k, Integers(n));
      for (int i = 0; i < k; i++) {
        b[i][p[i]] = 1;
        for (int j = p[i] + 1; j < n; j++)
          if (!(mask >> j & 1))
            free.push_back({i, j});
      }
      for (int x = 0; x < power3(free.size()); x++) {
        int y = x;
        for (auto ij : free) {
          b[ij.first][ij.second] = y % 3;
          y /= 3;
        }
        out.push_back(b);
      }
    }
  return out;
}
int coordinateIndex(Coordinate x) {
  return 27 * x[0] + 9 * x[1] + 3 * x[2] + x[3];
}
// Eisenstein integers a + b omega, with omega squared = -1 - omega.
struct Eisenstein {
  int a = 0, b = 0;
  bool operator==(const Eisenstein &x) const { return a == x.a && b == x.b; }
  int norm() const { return a * a + b * b - a * b; }
};
Eisenstein timesOmega(Eisenstein z) { return {-z.b, z.a - z.b}; }
using Polynomial = array<Eisenstein, 3>;
bool isZero(Polynomial z) {
  return z[0] == Eisenstein{} && z[1] == Eisenstein{} && z[2] == Eisenstein{};
}
bool equalUpToPhase(Polynomial a, Polynomial b, int gain = 1) {
  for (auto &z : b) {
    z.a *= gain;
    z.b *= gain;
  }
  for (int i = 0; i < 3; i++) {
    if (a == b)
      return true;
    for (auto &z : b)
      z = timesOmega(z);
  }
  return false;
}
// Each decoded component is a coefficient vector in the three independent
// polynomial modes U,V,W. A valid output is (0,1,1) or (-2,1,1) up to
// permutation and relative cube-root phases, times a common polynomial.
// The U mode is the projected |0>^6 stabilizer input. Exactness forces it
// to vanish. The V and W coordinates have Haar weights 3 and 2 in units
// of 1/1680 before the decoder normalization.
int terminalWeight(array<Polynomial, 3> r) {
  for (auto p : r)
    if (!(p[0] == Eisenstein{}))
      return 0;
  bool good = false;
  for (int i = 0; i < 3; i++) {
    Polynomial a = r[i], b = r[(i + 1) % 3], c = r[(i + 2) % 3];
    if (!isZero(b) && equalUpToPhase(b, c) &&
        (isZero(a) || equalUpToPhase(a, b, -2)))
      good = true;
  }
  if (!good)
    return 0;
  int sum = 0;
  for (auto u : r)
    sum += 3 * u[1].norm() + 2 * u[2].norm();
  return sum;
}
struct SourceTerm {
  int type, phase;
};
array<SourceTerm, 81> source;
// A computational coordinate is the cyclic orbit of
// (0,a,b,c,d,-a-b-c-d). For k=1 the coefficient is omega^{-j}, where j
// is the majority label (600 or 411) or missing label (330). Changing
// the common phase convention for an entire mode does not alter the test.
void initializeSources() {
  for (int i = 0; i < 81; i++) {
    auto a = toCoordinate(trits(i, 4));
    int e = mod3(-a[0] - a[1] - a[2] - a[3]);
    Integers counts(3);
    counts[0]++;
    counts[e]++;
    for (int x : a)
      counts[x]++;
    auto f = [&](int d) {
      return int(find(counts.begin(), counts.end(), d) - counts.begin());
    };
    if (f(6) < 3)
      source[i] = {0, mod3(-f(6))};
    else if (f(0) < 3)
      source[i] = {1, mod3(-f(0))};
    else if (f(4) < 3)
      source[i] = {2, mod3(-f(4))};
    else
      source[i] = {-1, 0};
  }
}
// For each codimension-one T in L, sum the values of the three L-characters
// extending each T-character. Then maximize over all possible next checks
// L for that T-character. A missing table entry has objective value zero.
void updateParents(ScoreTable &parent, const WeylBasis &L,
                   const Integers &values) {
  int k = L.size();
  static map<int, vector<Matrix>> parents;
  if (!parents.count(k))
    parents[k] = rrefSubspaces(k, k - 1);
  for (auto coefficients : parents[k]) {
    WeylBasis S(k - 1);
    for (int i = 0; i < k - 1; i++)
      for (int j = 0; j < 8; j++)
        for (int t = 0; t < k; t++)
          S[i][j] = mod3(S[i][j] + coefficients[i][t] * L[t][j]);
    // Keep the change-of-basis coefficients when reducing T canonically.
    // These same coefficients restrict the character to its new basis.
    for (int col = 0, r = 0; col < 8 && r < k - 1; col++) {
      int j = r;
      while (j < k - 1 && !S[j][col])
        j++;
      if (j == k - 1)
        continue;
      swap(S[j], S[r]);
      swap(coefficients[j], coefficients[r]);
      int a = S[r][col];
      for (auto &x : S[r])
        x = mod3(x * a);
      for (auto &x : coefficients[r])
        x = mod3(x * a);
      for (int i = 0; i < k - 1; i++)
        if (i != r) {
          int t = S[i][col];
          for (int v = 0; v < 8; v++)
            S[i][v] = mod3(S[i][v] - t * S[r][v]);
          for (int v = 0; v < k; v++)
            coefficients[i][v] =
                mod3(coefficients[i][v] - t * coefficients[r][v]);
        }
      r++;
    }
    Integers total(power3(k - 1));
    for (int i = 0; i < power3(k); i++)
      if (values[i]) {
        Integers c = trits(i, k);
        int t = 0;
        for (auto row : coefficients) {
          int a = 0;
          for (int v = 0; v < k; v++)
            a += row[v] * c[v];
          t = 3 * t + mod3(a);
        }
        total[t] += values[i];
      }
    auto &old = parent[S];
    if (old.empty())
      old = total;
    else
      for (int i = 0; i < (int)old.size(); i++)
        old[i] = max(old[i], total[i]);
  }
}
struct CosetPoint {
  int logicalLabel, coefficientIndex, coordinateIndex;
  Coordinate midpoint;
};
// The Z-character cuts out an (h+1)-flat containing three cosets of the
// translation space H. Lexicographically least representatives of the
// cosets have all H-pivot entries zero; hence they themselves form an
// affine line. Any ordering agrees with an affine logical coordinate.
// Store the position of each computational point in its coset and the
// midpoint needed by the symmetric Weyl phase. In F_3, 1/2 equals 2.
vector<CosetPoint> cosetPoints(const vector<Coordinate> &A,
                               const vector<Coordinate> &W,
                               Integers zCharacter) {
  int h = A.size();
  vector<Coordinate> representatives;
  array<bool, 81> done{};
  vector<CosetPoint> points;
  for (int p = 0; p < 81; p++) {
    if (done[p])
      continue;
    Coordinate x = toCoordinate(trits(p, 4));
    bool ok = true;
    for (size_t d = 0; d < W.size(); d++)
      if (dot4(W[d], x) != zCharacter[d])
        ok = false;
    if (!ok)
      continue;
    int j = representatives.size();
    representatives.push_back(x);
    for (int t = 0; t < power3(h); t++) {
      Coordinate a{};
      Integers tVector = trits(t, h);
      for (int d = 0; d < h; d++)
        for (int i = 0; i < 4; i++)
          a[i] = mod3(a[i] + tVector[d] * A[d][i]);
      Coordinate y{}, midpoint{};
      for (int i = 0; i < 4; i++) {
        y[i] = mod3(x[i] + a[i]);
        midpoint[i] = mod3(x[i] + 2 * a[i]);
      }
      done[coordinateIndex(y)] = 1;
      points.push_back({j, t, coordinateIndex(y), midpoint});
    }
  }
  assert(representatives.size() == 3);
  return points;
}
int main() {
  initializeSources();
  std::array<int, 4> sourceCounts{};
  for (const SourceTerm &term : source)
    sourceCounts[term.type + 1]++;
  if (sourceCounts != std::array<int, 4>{30, 1, 20, 30})
    throw std::logic_error("incorrect symmetric modes");
  ScoreTable parents;
  long long enumeratedSpaces = 0, acceptingSpaces = 0, acceptingCharacters = 0,
            eligible = 0;
  const Eisenstein roots[3] = {{1, 0}, {0, 1}, {-1, -1}};
  // Write L = span{(A_i,B_i),(0,W_j)}, with A a translation basis H
  // of dimension h, and W the s=3-h dimensional pure-Z subspace. An
  // accepting character must have a nonzero restriction to W: otherwise
  // |0> has nonzero overlap with this code. Thus h<=2 and lambda_Z!=0.
  for (int h = 0; h <= 2; h++) {
    int zRank = 3 - h;
    auto translationSpaces = rrefSubspaces(4, h),
         diagonalSpaces = rrefSubspaces(4, zRank);
    const int scale = 9 / power3(h);
    for (auto a : translationSpaces)
      for (auto w : diagonalSpaces) {
        vector<Coordinate> A, W;
        for (auto v : a)
          A.push_back(toCoordinate(v));
        for (auto v : w)
          W.push_back(toCoordinate(v));
        bool orthogonal = true;
        for (auto x : A)
          for (auto y : W)
            if (dot4(x, y))
              orthogonal = false;
        if (!orthogonal)
          continue;
        // Choose one representative B for each coset of the Z-axis modulo W
        // by requiring its entries at W pivots to vanish.
        vector<Coordinate> liftRepresentatives;
        for (int p = 0; p < 81; p++) {
          Coordinate x = toCoordinate(trits(p, 4));
          bool ok = true;
          for (Coordinate v : W) {
            int pivot = 0;
            while (!v[pivot])
              pivot++;
            if (x[pivot])
              ok = false;
          }
          if (ok)
            liftRepresentatives.push_back(x);
        }
        vector<vector<CosetPoint>> cosets(power3(zRank));
        for (int i = 1; i < power3(zRank); i++)
          cosets[i] = cosetPoints(A, W, trits(i, zRank));
        int count = 1;
        for (int d = 0; d < h; d++)
          count *= liftRepresentatives.size();
        vector<Integers> xCharacters;
        for (int i = 0; i < power3(h); i++)
          xCharacters.push_back(trits(i, h));
        // The rows of B range independently over F_3^4/W up to the
        // isotropy condition A_i.B_j=A_j.B_i. This enumerates every L
        // once because both H and W are in canonical reduced form.
        for (int k = 0; k < count; k++) {
          int x = k;
          vector<Coordinate> B;
          for (int d = 0; d < h; d++) {
            B.push_back(liftRepresentatives[x % liftRepresentatives.size()]);
            x /= liftRepresentatives.size();
          }
          if (h == 2 && dot4(A[0], B[1]) != dot4(A[1], B[0]))
            continue;
          enumeratedSpaces++;
          WeylBasis L(3);
          for (int d = 0; d < h; d++)
            for (int i = 0; i < 4; i++) {
              L[d][i] = A[d][i];
              L[d][i + 4] = B[d][i];
            }
          for (int d = 0; d < zRank; d++)
            for (int i = 0; i < 4; i++)
              L[d + h][i + 4] = W[d][i];
          Integers values(27);
          vector<Coordinate> zTranslation(power3(h));
          for (int t = 0; t < power3(h); t++)
            for (int d = 0; d < h; d++)
              for (int i = 0; i < 4; i++)
                zTranslation[t][i] =
                    mod3(zTranslation[t][i] + xCharacters[t][d] * B[d][i]);
          for (int zCharacterIndex = 1; zCharacterIndex < power3(zRank);
               zCharacterIndex++) {
            vector<array<int, 4>> points;
            for (auto e : cosets[zCharacterIndex]) {
              auto u = source[e.coordinateIndex];
              if (u.type >= 0)
                points.push_back(
                    {e.logicalLabel, e.coefficientIndex, u.type,
                     mod3(u.phase -
                          dot4(zTranslation[e.coefficientIndex], e.midpoint))});
            }
            // For x = r + A(t), the stabilizer eigenbra phase is
            // omega^{lambda_H(t) - B(t).(r + A(t)/2)}. The missing common
            // normalization in the amplitudes is 3^{-h/2}, included in scale.
            for (int xCharacterIndex = 0; xCharacterIndex < power3(h);
                 xCharacterIndex++) {
              eligible++;
              array<Polynomial, 3> rows{};
              for (auto e : points) {
                int p = e[3];
                for (int i = 0; i < h; i++)
                  p += xCharacters[e[1]][i] * xCharacters[xCharacterIndex][i];
                Eisenstein r = roots[mod3(p)];
                auto &c = rows[e[0]][e[2]];
                c.a += r.a;
                c.b += r.b;
              }
              int y = terminalWeight(rows) * scale;
              values[xCharacterIndex * power3(zRank) + zCharacterIndex] = y;
              if (y)
                acceptingCharacters++;
            }
          }
          if (*max_element(values.begin(), values.end()) > 0) {
            acceptingSpaces++;
            updateParents(parents, L, values);
          }
        }
      }
    cerr << "h " << h << " cumulative spaces " << enumeratedSpaces << " live "
         << acceptingSpaces << " leaves " << acceptingCharacters << " parents "
         << parents.size() << "\n";
  }
  for (int k = 2; k >= 1; k--) {
    ScoreTable smaller;
    int top = 0;
    map<int, int> rootHistogram;
    for (auto &e : parents) {
      updateParents(smaller, e.first, e.second);
      if (k == 1) {
        int sum = 0;
        for (int value : e.second)
          sum += value;
        rootHistogram[sum]++;
      }
      top = max(top, *max_element(e.second.begin(), e.second.end()));
    }
    cerr << "rank " << k << " parents " << parents.size() << " top " << top
         << "\n";
    if (k == 1) {
      std::cout << "first-check score histogram (score:count)\n";
      for (auto entry : rootHistogram)
        std::cout << entry.first << ":" << entry.second << " ";
      std::cout << "\n";
    }
    parents.swap(smaller);
  }
  int optimum = parents.at(WeylBasis{}).at(0);
  cout << "eligible characters " << eligible << "\n";
  cout << "best canonical score /15120: " << optimum
       << " (40% threshold 756)\n";
  if (enumeratedSpaces != 131080 || eligible != 2387840 ||
      acceptingSpaces != 33895 || acceptingCharacters != 74920 ||
      optimum != 756)
    throw std::logic_error("enumeration consistency check failed");
}
