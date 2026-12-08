// Ratio classes carried by Haar-optimal trees, per target orbit.
// Enumerate every target ray reachable by an exact six-copy stabilizer branch.
//
// Reduction (see Section 5 of the paper): WLOG the branch acts on the
// canonical collective sector (p,q)=(1,0), decoded to four logical qutrits.
// Its input promise is span{u,v,w'} (the paper's modes).  A branch operator
// with stabilizer Choi vector and rank-3 input code is, up to an output
// Clifford, three successive logical Pauli projections followed by a decode.
// We enumerate ALL such paths (3280 x 364 x 40 directions, 27 outcomes) using
// the paper's decode convention (verify_all_paulis.cpp, Eq. (3.4)), and keep
// every leaf whose u-image is zero and whose v- and w'-images are parallel
// and not both zero.  Each such leaf heralds the ray t = image, exactly, on
// every input.  We record the single-qutrit Clifford orbit of t and the
// ratio (a:b) with K v = a t, K w' = b t.
//
// Arithmetic on leaves is exact in Z[w]; orbit canonicalisation uses doubles
// with rounding (rays have small Eisenstein-integer entries).
//
// c++ -std=c++17 -O3 -pthread enumerate_targets.cpp -o enumerate_targets

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace {

constexpr std::array<int, 5> P3{1, 3, 9, 27, 81};
int digit(int v, int c) { return v / P3[c] % 3; }
int first_nonzero(int v) { int p = 0; while (v % 3 == 0) { v /= 3; ++p; } return p; }
int dot(int l, int r, int n) { int s = 0; for (int i = 0; i < n; ++i) s += digit(l, i) * digit(r, i); return s % 3; }
int translate(int pt, int d, int sc, int n) { int r = 0; for (int i = 0; i < n; ++i) r += ((digit(pt, i) + sc * digit(d, i)) % 3) * P3[i]; return r; }
int erase_digit(int v, int p) { int r = P3[p]; return v % r + r * (v / (3 * r)); }
int insert_zero(int v, int p) { int r = P3[p]; return v % r + 3 * r * (v / r); }

struct E {  // a + b w, w^2 = -1 - w
    long a = 0, b = 0;
    E rotate(int e) const { if (e == 1) return {-b, a - b}; if (e == 2) return {b - a, -a}; return *this; }
    bool zero() const { return a == 0 && b == 0; }
};
E operator+(E l, E r) { return {l.a + r.a, l.b + r.b}; }
E operator-(E l, E r) { return {l.a - r.a, l.b - r.b}; }
E operator*(E l, E r) { return {l.a * r.a - l.b * r.b, l.a * r.b + l.b * r.a - l.b * r.b}; }
std::complex<double> toc(E x) { const std::complex<double> w(-0.5, std::sqrt(3.0) / 2); return double(x.a) + double(x.b) * w; }

struct Row { E v, w; Row rotate(int e) const { return {v.rotate(e), w.rotate(e)}; } };
Row operator+(Row l, Row r) { return {l.v + r.v, l.w + r.w}; }

constexpr int absent = -1;
template <int S> struct State { std::array<Row, S> rows{}; int u_point = absent; };

struct Fiber { std::array<int, 3> index{}; std::array<int, 3> phase{}; };
struct Measurement {
    int shift, clock;
    std::array<std::array<Fiber, 27>, 3> fibers{};
    std::array<std::array<int, 81>, 3> point_image{};
};
std::array<std::vector<Measurement>, 5> measurements;

void enumerate_measurements(int n) {
    const int size = P3[n];
    for (int shift = 0; shift < size; ++shift)
        for (int clock = 0; clock < size; ++clock) {
            const int leading = shift == 0 ? clock : shift;
            if (leading == 0 || digit(leading, first_nonzero(leading)) != 1) continue;
            Measurement m; m.shift = shift; m.clock = clock;
            for (auto& o : m.point_image) o.fill(absent);
            const int pivot = first_nonzero(leading);
            if (shift == 0) {
                for (int pt = 0; pt < size; ++pt) {
                    const int o = dot(clock, pt, n), ch = erase_digit(pt, pivot);
                    m.fibers[o][ch].index[0] = pt; m.point_image[o][pt] = ch;
                }
            } else {
                const int zs = dot(clock, shift, n);
                for (int ch = 0; ch < size / 3; ++ch) {
                    const int base = insert_zero(ch, pivot), zb = dot(clock, base, n);
                    for (int o = 0; o < 3; ++o) {
                        Fiber& f = m.fibers[o][ch];
                        for (int t = 0; t < 3; ++t) {
                            const int pt = translate(base, shift, t, n);
                            const int ph = (o - zb) * t - (t == 2 ? zs : 0);
                            f.index[t] = pt; f.phase[t] = ((ph % 3) + 9) % 3; m.point_image[o][pt] = ch;
                        }
                    }
                }
            }
            measurements[n].push_back(m);
        }
    if (measurements[n].size() != size_t((size * size - 1) / 2)) throw std::logic_error("count");
}

template <int S>
State<S / 3> project(const State<S>& s, const Measurement& m, int o, int cu) {
    State<S / 3> c; c.u_point = cu;
    for (int i = 0; i < S / 3; ++i) {
        const Fiber& f = m.fibers[o][i];
        Row r = s.rows[f.index[0]];
        if (m.shift != 0) r = r + s.rows[f.index[1]].rotate(f.phase[1]) + s.rows[f.index[2]].rotate(f.phase[2]);
        c.rows[i] = r;
    }
    return c;
}

// ---------------- single-qutrit Clifford group (mod phase) -----------------
using C = std::complex<double>;
using M3 = std::array<C, 9>;
using V3 = std::array<C, 3>;
std::vector<M3> clifford;

M3 mul(const M3& A, const M3& B) { M3 R{}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 3; ++j) { C s = 0; for (int k = 0; k < 3; ++k) s += A[3 * i + k] * B[3 * k + j]; R[3 * i + j] = s; } return R; }
std::string mkey(const M3& A) {  // projective key: divide by first entry of largest-ish modulus
    int p = 0; while (std::abs(A[p]) < 1e-9) ++p;
    C ph = A[p] / std::abs(A[p]);
    std::ostringstream os;
    for (auto x : A) { C y = x / ph; os << std::lround(y.real() * 1e6) << ',' << std::lround(y.imag() * 1e6) << ';'; }
    return os.str();
}
void build_clifford() {
    const C w = std::polar(1.0, 2 * M_PI / 3);
    M3 F{}, D{}, X{};
    for (int y = 0; y < 3; ++y) for (int x = 0; x < 3; ++x) F[3 * y + x] = std::pow(w, x * y) / std::sqrt(3.0);
    for (int x = 0; x < 3; ++x) D[4 * x] = std::pow(w, x * x);
    for (int x = 0; x < 3; ++x) X[3 * ((x + 1) % 3) + x] = 1;
    std::map<std::string, M3> seen; M3 I{}; I[0] = I[4] = I[8] = 1;
    std::vector<M3> frontier{I}; seen[mkey(I)] = I;
    while (!frontier.empty()) {
        std::vector<M3> nxt;
        for (auto& g : frontier) for (auto* h : {&F, &D, &X}) { M3 k = mul(*h, g); auto key = mkey(k); if (!seen.count(key)) { seen[key] = k; nxt.push_back(k); } }
        frontier.swap(nxt);
    }
    for (auto& [k, g] : seen) clifford.push_back(g);
    if (clifford.size() != 216) throw std::logic_error("Clifford group size " + std::to_string(clifford.size()));
}
std::string ray_key(const V3& t) {
    int p = 0; while (std::abs(t[p]) < 1e-9) ++p;
    std::ostringstream os;
    for (int i = 0; i < 3; ++i) { C y = t[i] / t[p]; os << std::lround(y.real() * 1e6) << ',' << std::lround(y.imag() * 1e6) << ';'; }
    return os.str();
}
V3 act(const M3& g, const V3& t) { V3 r{}; for (int i = 0; i < 3; ++i) for (int k = 0; k < 3; ++k) r[i] += g[3 * i + k] * t[k]; return r; }
std::pair<std::string, int> orbit_canon(const V3& t) {
    std::set<std::string> orb;
    for (auto& g : clifford) orb.insert(ray_key(act(g, t)));
    return {*orb.begin(), int(orb.size())};
}

State<81> initial_state() {
    State<81> st; st.u_point = 0;
    for (int pt = 0; pt < 81; ++pt) {
        std::array<int, 3> cnt{1, 0, 0}; int sum = 0;
        for (int i = 0; i < 4; ++i) { int x = digit(pt, i); ++cnt[x]; sum += x; }
        ++cnt[(12 - sum) % 3];
        for (int l = 0; l < 3; ++l) {
            E ph = E{1, 0}.rotate((3 - l) % 3);
            if (cnt[l] == 0 && cnt[(l + 1) % 3] == 3) st.rows[pt].v = ph;
            if (cnt[l] == 4) st.rows[pt].w = ph;
        }
    }
    return st;
}


// ----------------------- per-orbit optimal Haar yield ----------------------
// Same recursion as the paper's Eq. (3.6), run simultaneously for every
// achievable target orbit: component k accepts exactly the leaves whose ray
// lies in orbit k.  Component maxima are taken independently, since each
// target has its own optimal tree.
constexpr int NO = 6;
std::unordered_map<std::string, int> ray_orbit;
std::vector<std::string> orbit_name;
void register_orbit(const std::string& name, V3 t) {
    int k = int(orbit_name.size()); orbit_name.push_back(name);
    for (auto& g : clifford) ray_orbit[ray_key(act(g, t))] = k;
}
long enorm(E x) { return x.a * x.a - x.a * x.b + x.b * x.b; }
int TARGET = 0;
std::map<std::string, int> ratio_id; std::vector<std::string> ratio_names;
struct SM { long s = 0; unsigned mask = 0; };
// Ratio class of a compatible leaf: (1:0), (0:1) or b/a rounded.
int ratio_class(const std::array<E,3>& v, const std::array<E,3>& w, bool vz, bool wz) {
    std::string k;
    if (vz) k = "(0:1)"; else if (wz) k = "(1:0)";
    else { int i = 0; while (v[i].zero()) ++i; C r = toc(w[i]) / toc(v[i]);
        std::ostringstream os; os << "b/a=" << std::lround(r.real()*1000) << "e-3," << std::lround(r.imag()*1000) << "e-3"; k = os.str(); }
    auto it = ratio_id.find(k); if (it != ratio_id.end()) return it->second;
    static std::mutex m; std::lock_guard<std::mutex> g(m);
    it = ratio_id.find(k); if (it != ratio_id.end()) return it->second;
    int id = int(ratio_names.size()); ratio_names.push_back(k); ratio_id[k] = id; return id;
}
SM leaf_sm(const State<3>& s) {
    SM r; if (s.u_point != absent) return r;
    std::array<E, 3> v{s.rows[0].v, s.rows[1].v, s.rows[2].v}, w{s.rows[0].w, s.rows[1].w, s.rows[2].w};
    bool vz = v[0].zero() && v[1].zero() && v[2].zero(), wz = w[0].zero() && w[1].zero() && w[2].zero();
    if (vz && wz) return r;
    for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j) if (!(v[i] * w[j] - v[j] * w[i]).zero()) return r;
    const auto& t = vz ? w : v;
    auto it = ray_orbit.find(ray_key(V3{toc(t[0]), toc(t[1]), toc(t[2])}));
    if (it == ray_orbit.end() || it->second != TARGET) return r;
    for (int i = 0; i < 3; ++i) r.s += 3 * enorm(v[i]) + 2 * enorm(w[i]);
    r.mask = 1u << ratio_class(v, w, vz, wz); return r;
}
template <int S> SM bestsm(const State<S>& s, int n);
template <int S> SM msm(const State<S>& s, int n, const Measurement& m) {
    SM tot;
    for (int o = 0; o < 3; ++o) {
        const int cu = s.u_point == absent ? absent : m.point_image[o][s.u_point];
        auto c = project(s, m, o, cu);
        SM sub; if constexpr (S == 9) sub = leaf_sm(c); else sub = bestsm(c, n - 1);
        tot.s += sub.s; tot.mask |= sub.mask;
    }
    if (m.shift == 0) tot.s *= 3;
    return tot;
}
// Among optimal continuations prefer the one whose accepted leaves carry the
// most ratio classes (greedy; a positive answer is a witness, a negative one is not a proof).
template <int S> SM bestsm(const State<S>& s, int n) {
    SM b;
    for (const Measurement& m : measurements[n]) { auto x = msm(s, n, m);
        if (x.s > b.s || (x.s == b.s && __builtin_popcount(x.mask) > __builtin_popcount(b.mask))) b = x; }
    return b;
}
}  // namespace
int main(int argc, char** argv) {
    TARGET = std::atoi(argv[1]);
    build_clifford();
    for (int n = 2; n <= 4; ++n) enumerate_measurements(n);
    const C w(-0.5, std::sqrt(3.0) / 2);
    register_orbit("Norrell (0,1,1)", {0, 1, 1});
    register_orbit("Strange (0,1,-1)", {0, 1, -1});
    register_orbit("O72a (0,2+w,-3-3w)", {0, 2.0 + w, -3.0 - 3.0 * w});
    register_orbit("O72b (0,3w,1-w)", {0, 3.0 * w, 1.0 - w});
    register_orbit("O108a (-4-4w,1,w)", {-4.0 - 4.0 * w, 1, w});
    register_orbit("O108b (1,-1,-1)", {1, -1, -1});
    const auto st = initial_state();
    const int N = int(measurements[4].size());
    std::vector<SM> per(N); std::atomic<int> next{0}; std::vector<std::thread> pool;
    for (unsigned t = 0; t < std::max(1u, std::thread::hardware_concurrency()); ++t)
        pool.emplace_back([&] { for (int i; (i = next++) < N;) per[i] = msm(st, 4, measurements[4][i]); });
    for (auto& th : pool) th.join();
    long best = 0; for (auto& x : per) best = std::max(best, x.s);
    std::cout << "target " << orbit_name[TARGET] << ": best sector score " << best << "\n";
    for (int i = 0; i < N; ++i) if (per[i].s == best) {
        std::cout << "  optimal first direction shift=" << measurements[4][i].shift << " clock=" << measurements[4][i].clock << " ratio classes in greedy optimal tree:";
        for (int r = 0; r < int(ratio_names.size()); ++r) if (per[i].mask >> r & 1) std::cout << ' ' << ratio_names[r];
        std::cout << "\n";
    }
}
