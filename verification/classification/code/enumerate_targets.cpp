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

// ---------------------------------- leaves ---------------------------------
struct OrbitInfo { std::string rep; int size = 0; long long leaves = 0; std::map<std::string, long long> ratios; std::string example; };
std::mutex mu;
std::map<std::string, OrbitInfo> orbits;  // keyed by canonical rep
std::unordered_map<std::string, std::string> raycache;

struct Local { std::map<std::pair<std::string, std::string>, long long> hits; long long compat = 0, leaves = 0; };

std::string ratio_key(E a, E b) {  // (a:b), a = coefficient on v, b on w'
    if (a.zero()) return "v:0";            // only w' contributes
    if (b.zero()) return "w:0";            // only v contributes
    C r = toc(b) / toc(a);
    long re = std::lround(r.real() * 1e6), im = std::lround(r.imag() * 1e6);
    std::ostringstream os; os << "b/a=" << re / 1e6 << (im >= 0 ? "+" : "") << im / 1e6 << "i";
    return os.str();
}

void leaf(const State<3>& s, Local& L) {
    ++L.leaves;
    if (s.u_point != absent) return;
    std::array<E, 3> v{s.rows[0].v, s.rows[1].v, s.rows[2].v}, w{s.rows[0].w, s.rows[1].w, s.rows[2].w};
    bool vz = v[0].zero() && v[1].zero() && v[2].zero(), wz = w[0].zero() && w[1].zero() && w[2].zero();
    if (vz && wz) return;
    for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j) if (!(v[i] * w[j] - v[j] * w[i]).zero()) return;
    ++L.compat;
    const auto& t = vz ? w : v;
    E a{0, 0}, b{0, 0};
    // K v = a t, K w' = b t with t the stored vector; find the ratio.
    if (vz) { a = {0, 0}; b = {1, 0}; }
    else if (wz) { a = {1, 0}; b = {0, 0}; }
    else { int i = 0; while (v[i].zero()) ++i; a = v[i]; b = w[i]; }
    V3 tc{toc(t[0]), toc(t[1]), toc(t[2])};
    std::string rk = ray_key(tc);
    std::ostringstream ex; for (int i = 0; i < 3; ++i) ex << "(" << t[i].a << (t[i].b >= 0 ? "+" : "") << t[i].b << "w)";
    L.hits[{rk, ratio_key(a, b) + "|" + ex.str()}]++;
}

template <int S> void search(const State<S>& s, int n, Local& L) {
    for (const Measurement& m : measurements[n])
        for (int o = 0; o < 3; ++o) {
            const int cu = s.u_point == absent ? absent : m.point_image[o][s.u_point];
            auto c = project(s, m, o, cu);
            if constexpr (S == 9) leaf(c, L); else search(c, n - 1, L);
        }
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

}  // namespace

int main(int argc, char** argv) {
    build_clifford();
    for (int n = 2; n <= 4; ++n) enumerate_measurements(n);
    const auto st = initial_state();
    int limit = argc > 1 ? std::atoi(argv[1]) : int(measurements[4].size());
    unsigned nt = std::max(1u, std::thread::hardware_concurrency());
    std::atomic<int> next{0};
    std::vector<Local> locals(nt);
    std::vector<std::thread> pool;
    for (unsigned t = 0; t < nt; ++t)
        pool.emplace_back([&, t] {
            for (int i; (i = next++) < limit;) {
                const Measurement& m = measurements[4][i];
                for (int o = 0; o < 3; ++o) {
                    const int cu = m.point_image[o][st.u_point];
                    auto c = project(st, m, o, cu);
                    search(c, 3, locals[t]);
                }
            }
        });
    for (auto& th : pool) th.join();
    long long leaves = 0, compat = 0;
    std::map<std::pair<std::string, std::string>, long long> hits;
    for (auto& L : locals) { leaves += L.leaves; compat += L.compat; for (auto& [k, c] : L.hits) hits[k] += c; }
    // group by orbit
    for (auto& [k, c] : hits) {
        const std::string& rk = k.first;
        auto it = raycache.find(rk);
        std::string canon; int sz;
        // recompute ray from key cheaply: parse example vector from k.second
        std::string ex = k.second.substr(k.second.find('|') + 1);
        V3 t{}; { int i = 0; long a, b; const char* p = ex.c_str(); while (i < 3 && std::sscanf(p, "(%ld%ldw)", &a, &b) == 2) { t[i++] = toc(E{a, b}); p = std::strchr(p, ')') + 1; } }
        auto [cn, size] = orbit_canon(t); canon = cn; sz = size;
        auto& O = orbits[canon]; O.rep = canon; O.size = sz; O.leaves += c;
        O.ratios[k.second.substr(0, k.second.find('|'))] += c;
        if (O.example.empty()) O.example = ex;
    }
    std::cout << "first directions used: " << limit << "\nleaves: " << leaves << "\ncompatible leaves: " << compat << "\norbits: " << orbits.size() << "\n\n";
    for (auto& [k, O] : orbits) {
        std::cout << "ORBIT size " << O.size << "  leaves " << O.leaves << "  example ray " << O.example << "\n  canonical normalised rep: " << O.rep << "\n";
        for (auto& [r, c] : O.ratios) std::cout << "    ratio " << r << "  leaves " << c << "\n";
    }
    return 0;
}
