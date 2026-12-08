// Exact (floating-point-free) six-copy target classification and per-orbit
// Haar optima.  Replaces the floating ray keys of enumerate_targets.cpp and
// orbit_yields.cpp by exact Z[w] projective keys (exact_ray.h).
//   exact_targets enumerate   -> orbits, exact ratio classes, example paths,
//                                count of compatible leaves in no orbit (must be 0)
//   exact_targets yields      -> per-orbit recursion; aborts if any compatible
//                                leaf lies outside the registered orbits
// c++ -std=c++17 -O3 -pthread exact_targets.cpp -o exact_targets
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
// All arithmetic, including orbit identification, is exact in Z[w]: rays are
// compared by the exact projective keys of exact_ray.h.  (The earlier
// floating-point programs enumerate_targets.cpp and orbit_yields.cpp are kept
// only for the record.)

#include "exact_ray.h"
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


// ======================= exact orbit identification =======================
// Leaf vectors are converted to exact::Z and identified by exact::key (no
// floating point anywhere in this program).
exact::Z ex(E x) { return {x.a, x.b}; }
std::map<exact::Key3, int> ray_orbit;      // exact key -> orbit index
std::vector<std::string> orbit_name;
std::vector<size_t> orbit_size;
void register_orbit(const std::string& name, exact::V3 t) {
    auto orb = exact::orbit(t);
    int k = int(orbit_name.size()); orbit_name.push_back(name); orbit_size.push_back(orb.size());
    for (auto& [key, v] : orb) { if (ray_orbit.count(key)) throw std::logic_error("orbits overlap"); ray_orbit[key] = k; }
}
constexpr int NO = 6;       // nonstabilizer orbits 0..5; stabilizer = 6
constexpr int STAB = 6;

// Exact ratio class (a:b) with K v' = a t, K w' = b t.
std::string ratio_name(const std::array<long, 4>& k) {
    // Compare with named classes via their exact keys.
    static std::map<std::array<long, 4>, std::string> names;
    if (names.empty()) {
        using exact::Z;
        std::vector<std::pair<std::array<Z, 2>, std::string>> L = {
            {{Z{1, 0}, Z{0, 0}}, "(1:0) v only"}, {{Z{0, 0}, Z{1, 0}}, "(0:1) w' only"},
            {{Z{1, 0}, Z{1, 0}}, "b/a=1"}, {{Z{1, 0}, Z{0, 1}}, "b/a=w"}, {{Z{1, 0}, Z{-1, -1}}, "b/a=w^2"},
            {{Z{1, 0}, Z{-2, 0}}, "b/a=-2"}, {{Z{1, 0}, Z{0, -2}}, "b/a=-2w"}, {{Z{1, 0}, Z{2, 2}}, "b/a=-2w^2"},
            {{Z{2, 0}, Z{-1, 0}}, "b/a=-1/2"}, {{Z{2, 0}, Z{0, -1}}, "b/a=-w/2"}, {{Z{2, 0}, Z{1, 1}}, "b/a=-w^2/2"}};
        for (auto& [v, n] : L) names[exact::key<2>(v)] = n;
    }
    auto it = names.find(k);
    if (it != names.end()) return it->second;
    return "key(" + std::to_string(k[0]) + "," + std::to_string(k[1]) + "," + std::to_string(k[2]) + "," + std::to_string(k[3]) + ")";
}

// Leaf classification: returns orbit index (0..5 nonstab, 6 stab), -1 if not
// compatible, -2 if compatible but in no registered orbit.
int classify(const State<3>& s, std::array<long, 4>& rkey, long& score) {
    score = 0;
    if (s.u_point != absent) return -1;
    std::array<E, 3> v{s.rows[0].v, s.rows[1].v, s.rows[2].v}, w{s.rows[0].w, s.rows[1].w, s.rows[2].w};
    bool vz = v[0].zero() && v[1].zero() && v[2].zero(), wz = w[0].zero() && w[1].zero() && w[2].zero();
    if (vz && wz) return -1;
    for (int i = 0; i < 3; ++i) for (int j = i + 1; j < 3; ++j) if (!(v[i] * w[j] - v[j] * w[i]).zero()) return -1;
    const auto& t = vz ? w : v;
    if (vz) rkey = exact::key<2>({exact::Z{0, 0}, exact::Z{1, 0}});
    else { int i = 0; while (v[i].zero()) ++i; rkey = exact::key<2>({ex(v[i]), ex(w[i])}); }
    for (int i = 0; i < 3; ++i) {
        auto n = [](E x) { return x.a * x.a - x.a * x.b + x.b * x.b; };
        score += 3 * n(v[i]) + 2 * n(w[i]);
    }
    auto it = ray_orbit.find(exact::key<3>({ex(t[0]), ex(t[1]), ex(t[2])}));
    return it == ray_orbit.end() ? -2 : it->second;
}

// ------------------------------ mode: enumerate ----------------------------
using Path = std::array<int, 9>;
struct Tally {
    long long leaves = 0, compat = 0, unmatched = 0;
    std::map<std::pair<int, std::array<long, 4>>, std::pair<long long, Path>> cls;
    std::vector<std::pair<exact::Key3, Path>> unmatched_examples;
};
template <int S> void enum_search(const State<S>& s, int n, Path& path, int depth, Tally& T) {
    for (const Measurement& m : measurements[n])
        for (int o = 0; o < 3; ++o) {
            path[3 * depth] = m.shift; path[3 * depth + 1] = m.clock; path[3 * depth + 2] = o;
            const int cu = s.u_point == absent ? absent : m.point_image[o][s.u_point];
            auto c = project(s, m, o, cu);
            if constexpr (S == 9) {
                ++T.leaves;
                std::array<long, 4> rk; long sc;
                int k = classify(c, rk, sc);
                if (k == -1) continue;
                ++T.compat;
                if (k == -2) { ++T.unmatched; if (T.unmatched_examples.size() < 5) T.unmatched_examples.push_back({{}, path}); continue; }
                auto& e = T.cls[{k, rk}]; if (e.first++ == 0) e.second = path;
            } else enum_search(c, n - 1, path, depth + 1, T);
        }
}

// ------------------------------ mode: yields -------------------------------
using Score = std::array<long, NO>;
template <int S> Score best(const State<S>& s, int n);
template <int S> Score meas_score(const State<S>& s, int n, const Measurement& m) {
    Score tot{};
    for (int o = 0; o < 3; ++o) {
        const int cu = s.u_point == absent ? absent : m.point_image[o][s.u_point];
        auto c = project(s, m, o, cu);
        Score sub{};
        if constexpr (S == 9) {
            std::array<long, 4> rk; long sc; int k = classify(c, rk, sc);
            if (k == -2) throw std::logic_error("compatible leaf outside registered orbits");
            if (k >= 0 && k < NO) sub[k] = sc;
        } else sub = best(c, n - 1);
        for (int k = 0; k < NO; ++k) tot[k] += sub[k];
    }
    if (m.shift == 0) for (auto& x : tot) x *= 3;
    return tot;
}
template <int S> Score best(const State<S>& s, int n) {
    Score b{};
    for (const Measurement& m : measurements[n]) { auto sc = meas_score(s, n, m); for (int k = 0; k < NO; ++k) b[k] = std::max(b[k], sc[k]); }
    return b;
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
    const std::string mode = argc > 1 ? argv[1] : "enumerate";
    for (int n = 2; n <= 4; ++n) enumerate_measurements(n);
    using exact::Z;
    register_orbit("Norrell (0,1,1)", {Z{0, 0}, Z{1, 0}, Z{1, 0}});
    register_orbit("Strange (0,1,-1)", {Z{0, 0}, Z{1, 0}, Z{-1, 0}});
    register_orbit("O72a (0,2+w,-3-3w)", {Z{0, 0}, Z{2, 1}, Z{-3, -3}});
    register_orbit("O72b (0,3w,1-w)", {Z{0, 0}, Z{0, 3}, Z{1, -1}});
    register_orbit("O108a (2,1,1)", {Z{2, 0}, Z{1, 0}, Z{1, 0}});
    register_orbit("O108b (1,1,-1)", {Z{1, 0}, Z{1, 0}, Z{-1, 0}});
    register_orbit("stabilizer", {Z{1, 0}, Z{0, 0}, Z{0, 0}});
    for (size_t k = 0; k < orbit_name.size(); ++k) std::cout << "exact orbit " << orbit_name[k] << ": " << orbit_size[k] << " rays\n";
    const std::vector<size_t> expect{36, 9, 72, 72, 108, 108, 12};
    if (orbit_size != expect) throw std::logic_error("unexpected exact orbit sizes");
    const auto st = initial_state();
    const int N = int(measurements[4].size());
    unsigned nt = std::max(1u, std::thread::hardware_concurrency());
    std::atomic<int> next{0};
    std::vector<std::thread> pool;
    if (mode == "enumerate") {
        std::vector<Tally> T(nt);
        for (unsigned t = 0; t < nt; ++t)
            pool.emplace_back([&, t] { Path p{}; for (int i; (i = next++) < N;) {
                const Measurement& m = measurements[4][i];
                for (int o = 0; o < 3; ++o) { p[0] = m.shift; p[1] = m.clock; p[2] = o;
                    auto c = project(st, m, o, m.point_image[o][st.u_point]); enum_search(c, 3, p, 1, T[t]); } } });
        for (auto& th : pool) th.join();
        Tally all;
        for (auto& x : T) { all.leaves += x.leaves; all.compat += x.compat; all.unmatched += x.unmatched;
            for (auto& [k, v] : x.cls) { auto& e = all.cls[k]; if (e.first == 0) e.second = v.second; e.first += v.first; } }
        std::cout << "leaves " << all.leaves << "\ncompatible " << all.compat << "\nunmatched (compatible, in no registered orbit): " << all.unmatched << "\n";
        std::map<int, long long> per;
        for (auto& [k, v] : all.cls) per[k.first] += v.first;
        for (auto& [k, c] : per) std::cout << "orbit " << orbit_name[k] << ": " << c << " compatible leaves\n";
        std::cout << "\n# one example path per (orbit, exact ratio class): shift clock outcome x3\n";
        for (auto& [k, v] : all.cls) {
            std::cout << "CLASS " << orbit_name[k.first] << " | " << ratio_name(k.second) << " | leaves " << v.first << " | path";
            for (int x : v.second) std::cout << ' ' << x;
            std::cout << "\n";
        }
    } else {
        std::vector<Score> per(N);
        for (unsigned t = 0; t < nt; ++t)
            pool.emplace_back([&] { for (int i; (i = next++) < N;) per[i] = meas_score(st, 4, measurements[4][i]); });
        for (auto& th : pool) th.join();
        for (int k = 0; k < NO; ++k) {
            std::map<long, std::array<int, 2>> hist;
            for (int i = 0; i < N; ++i) ++hist[per[i][k]][measurements[4][i].shift != 0];
            long b = hist.rbegin()->first;
            std::cout << "== " << orbit_name[k] << "\nscore\tdiagonal\tnondiagonal\n";
            for (auto& [sc, c] : hist) std::cout << sc << '\t' << c[0] << '\t' << c[1] << '\n';
            std::cout << "best sector score " << b << " / 45360 ; eight-sector Haar yield = " << 8 * b << "/45360\n\n";
        }
    }
}
