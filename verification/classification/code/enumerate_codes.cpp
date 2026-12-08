// Second, tree-free exhaustive enumeration of six-copy targets.
//
// After the analytic reduction (Section 5 of the paper), a productive
// branch is (output Clifford) o (decoder of a rank-3 stabilizer code Q on the
// four decoded qutrits of sector (1,0)).  Here we enumerate EVERY such code
// directly: all 3-dimensional isotropic subspaces L of F_3^8 (via reduced row
// echelon form) and all 27 eigenvalue patterns.  27*Q = prod_i sum_c w^{-c l_i}
// W_{g_i}^c is applied to the modes u, v, w' in exact Z[w] arithmetic.  A code
// is compatible if Q u = 0 and Q v, Q w' are parallel, not both zero.  The
// logical state t is identified by a Clifford invariant computed inside the
// code: for each of the 4 logical Pauli directions (classes of L^perp/L), the
// sorted outcome distribution of t.  No tree, no decode convention, no code
// shared with verify_all_paulis.cpp.
//
// c++ -std=c++17 -O3 -pthread enumerate_codes.cpp -o enumerate_codes

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <complex>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <vector>

using Vec8 = std::array<int, 8>;  // (p1..p4, q1..q4)
struct E { long a = 0, b = 0; };  // a + b w
inline E add(E x, E y) { return {x.a + y.a, x.b + y.b}; }
inline E sub(E x, E y) { return {x.a - y.a, x.b - y.b}; }
inline E mul(E x, E y) { return {x.a * y.a - x.b * y.b, x.a * y.b + x.b * y.a - x.b * y.b}; }
inline E rot(E x, int e) { e = ((e % 3) + 3) % 3; if (e == 1) return {-x.b, x.a - x.b}; if (e == 2) return {x.b - x.a, -x.a}; return x; }
inline bool zero(E x) { return x.a == 0 && x.b == 0; }
using CV = std::array<E, 81>;
using C = std::complex<double>;
inline C toc(E x) { return C(double(x.a) - 0.5 * x.b, std::sqrt(3.0) / 2 * x.b); }

int dig(int v, int i) { static const int P[] = {1, 3, 9, 27, 81}; return v / P[i] % 3; }
int idx(const int* d) { return d[0] + 3 * d[1] + 9 * d[2] + 27 * d[3]; }

// (X^p Z^q x)[y+p] = w^{q.y} x[y]
CV weyl(const Vec8& g, const CV& x) {
    CV r{};
    for (int y = 0; y < 81; ++y) {
        int d[4], e = 0;
        for (int i = 0; i < 4; ++i) { d[i] = (dig(y, i) + g[i]) % 3; e += g[4 + i] * dig(y, i); }
        r[idx(d)] = rot(x[y], e);
    }
    return r;
}
int symp(const Vec8& g, const Vec8& h) { int s = 0; for (int i = 0; i < 4; ++i) s += g[4 + i] * h[i] - g[i] * h[4 + i]; return ((s % 3) + 3) % 3; }

std::array<CV, 3> modes() {
    CV u{}, v{}, w{};
    u[0] = {1, 0};
    for (int y = 0; y < 81; ++y) {
        int cnt[3] = {1, 0, 0}, s = 0;
        for (int i = 0; i < 4; ++i) { ++cnt[dig(y, i)]; s += dig(y, i); }
        ++cnt[(12 - s) % 3];
        for (int l = 0; l < 3; ++l) {
            if (cnt[l] == 0 && cnt[(l + 1) % 3] == 3) v[y] = rot({1, 0}, -l);
            if (cnt[l] == 4) w[y] = rot({1, 0}, -l);
        }
    }
    return {u, v, w};
}

// ---------- Clifford invariant of a state inside a code -------------------
using Inv = std::vector<std::array<double, 3>>;
Inv invariant_in_code(const std::vector<std::complex<double>>& t, const std::vector<Vec8>& dirs) {
    Inv out;
    double nt = 0; for (auto z : t) nt += std::norm(z);
    const C w(-0.5, std::sqrt(3.0) / 2);
    for (const auto& h : dirs) {
        // images W_h^m t, m=0,1,2 (floating)
        std::array<std::vector<C>, 3> im; im[0] = t;
        for (int m = 1; m < 3; ++m) {
            im[m].assign(81, 0);
            for (int y = 0; y < 81; ++y) {
                int d[4], e = 0;
                for (int i = 0; i < 4; ++i) { d[i] = (dig(y, i) + h[i]) % 3; e += h[4 + i] * dig(y, i); }
                im[m][idx(d)] = std::pow(w, e % 3) * im[m - 1][y];
            }
        }
        std::array<double, 3> pr{};
        for (int j = 0; j < 3; ++j) {
            double s = 0;
            for (int y = 0; y < 81; ++y) { C z = 0; for (int m = 0; m < 3; ++m) z += std::pow(w, (-m * j % 3 + 3) % 3) * im[m][y]; s += std::norm(z / 3.0); }
            pr[j] = s / nt;
        }
        for (auto& x : pr) x = std::round(x * 1e6) / 1e6;  // round before sorting (ties)
        std::sort(pr.begin(), pr.end());
        out.push_back(pr);
    }
    std::sort(out.begin(), out.end());
    return out;
}
Inv invariant_single(std::array<C, 3> t) {
    const C w(-0.5, std::sqrt(3.0) / 2);
    double nt = 0; for (auto z : t) nt += std::norm(z);
    Inv out;
    for (auto [p, q] : std::vector<std::pair<int, int>>{{0, 1}, {1, 0}, {1, 1}, {1, 2}}) {
        std::array<std::array<C, 3>, 3> im; im[0] = t;
        for (int m = 1; m < 3; ++m) for (int y = 0; y < 3; ++y) im[m][(y + p) % 3] = std::pow(w, q * y % 3) * im[m - 1][y];
        std::array<double, 3> pr{};
        for (int j = 0; j < 3; ++j) { double s = 0; for (int y = 0; y < 3; ++y) { C z = 0; for (int m = 0; m < 3; ++m) z += std::pow(w, (-m * j % 3 + 3) % 3) * im[m][y]; s += std::norm(z / 3.0); } pr[j] = s / nt; }
        for (auto& x : pr) x = std::round(x * 1e6) / 1e6;
        std::sort(pr.begin(), pr.end()); out.push_back(pr);
    }
    std::sort(out.begin(), out.end());
    return out;
}
bool same(const Inv& a, const Inv& b) { for (int i = 0; i < 4; ++i) for (int j = 0; j < 3; ++j) if (std::abs(a[i][j] - b[i][j]) > 1e-7) return false; return true; }

int main() {
    const auto md = modes();
    const C w(-0.5, std::sqrt(3.0) / 2);
    std::vector<std::pair<std::string, Inv>> known = {
        {"stabilizer", invariant_single({1, 0, 0})},
        {"Norrell", invariant_single({0, 1, 1})},
        {"Strange", invariant_single({0, 1, -1})},
        {"O72 (a or b)", invariant_single({0, std::sqrt(3.0), C(0, -1)})},
        {"O108a", invariant_single({2, 1, 1})},
        {"O108b", invariant_single({1, 1, -1})},
    };
    // enumerate RREF 3x8 matrices over F_3, keep isotropic ones
    std::vector<std::array<Vec8, 3>> spaces;
    for (int c0 = 0; c0 < 8; ++c0) for (int c1 = c0 + 1; c1 < 8; ++c1) for (int c2 = c1 + 1; c2 < 8; ++c2) {
        int piv[3] = {c0, c1, c2};
        std::vector<std::pair<int, int>> freepos;  // (row, col)
        for (int r = 0; r < 3; ++r) for (int c = piv[r] + 1; c < 8; ++c) if (c != c0 && c != c1 && c != c2) freepos.push_back({r, c});
        long total = 1; for (size_t i = 0; i < freepos.size(); ++i) total *= 3;
        for (long code = 0; code < total; ++code) {
            std::array<Vec8, 3> g{}; long cc = code;
            for (int r = 0; r < 3; ++r) g[r][piv[r]] = 1;
            for (auto [r, c] : freepos) { g[r][c] = cc % 3; cc /= 3; }
            if (symp(g[0], g[1]) || symp(g[0], g[2]) || symp(g[1], g[2])) continue;
            spaces.push_back(g);
        }
    }
    std::cout << "isotropic 3-dimensional subspaces: " << spaces.size() << " (expected 918400)\n";
    std::mutex mu;
    std::map<std::string, long> orbit_codes;            // orbit -> #compatible codes
    std::map<std::string, std::map<std::string, long>> orbit_ratios;
    long compatible = 0, unknown = 0, total_codes = 0;
    std::atomic<size_t> next{0};
    std::vector<std::thread> pool;
    for (unsigned th = 0; th < std::max(1u, std::thread::hardware_concurrency()); ++th)
        pool.emplace_back([&] {
            std::map<std::string, long> oc; std::map<std::string, std::map<std::string, long>> orr; long cp = 0, un = 0, tc = 0;
            for (size_t s; (s = next++) < spaces.size();) {
                const auto& g = spaces[s];
                // images O_c x for c in F_3^3, x in {u,v,w'}
                std::array<std::array<CV, 27>, 3> img;
                for (int k = 0; k < 3; ++k)
                    for (int c = 0; c < 27; ++c) {
                        CV x = md[k];
                        for (int i = 0; i < 3; ++i) for (int m = 0; m < dig(c, i); ++m) x = weyl(g[i], x);
                        img[k][c] = x;
                    }
                // L^perp / L logical directions (computed lazily)
                std::vector<Vec8> dirs; bool have_dirs = false;
                for (int lam = 0; lam < 27; ++lam) {
                    ++tc;
                    std::array<CV, 3> q{};
                    for (int k = 0; k < 3; ++k)
                        for (int c = 0; c < 27; ++c) {
                            int e = -(dig(c, 0) * dig(lam, 0) + dig(c, 1) * dig(lam, 1) + dig(c, 2) * dig(lam, 2));
                            for (int y = 0; y < 81; ++y) q[k][y] = add(q[k][y], rot(img[k][c][y], e));
                        }
                    bool uz = true; for (auto z : q[0]) if (!zero(z)) { uz = false; break; }
                    if (!uz) continue;
                    bool vz = true, wz = true;
                    for (int y = 0; y < 81; ++y) { if (!zero(q[1][y])) vz = false; if (!zero(q[2][y])) wz = false; }
                    if (vz && wz) continue;
                    bool par = true;
                    if (!vz && !wz) {
                        int i0 = 0; while (zero(q[1][i0])) ++i0;
                        for (int y = 0; y < 81 && par; ++y) if (!zero(sub(mul(q[1][y], q[2][i0]), mul(q[2][y], q[1][i0])))) par = false;
                    }
                    if (!par) continue;
                    ++cp;
                    if (!have_dirs) {
                        have_dirs = true;
                        // enumerate L^perp, quotient by L, pick 4 projective directions
                        std::vector<Vec8> Lset;
                        for (int c = 0; c < 27; ++c) { Vec8 l{}; for (int i = 0; i < 3; ++i) for (int j = 0; j < 8; ++j) l[j] = (l[j] + dig(c, i) * g[i][j]) % 3; Lset.push_back(l); }
                        auto inL = [&](const Vec8& h) { for (auto& l : Lset) if (l == h) return true; return false; };
                        std::vector<Vec8> chosen;
                        for (int code = 1; code < 6561 && chosen.size() < 4; ++code) {
                            Vec8 h; int cc = code; for (int j = 0; j < 8; ++j) { h[j] = cc % 3; cc /= 3; }
                            if (symp(h, g[0]) || symp(h, g[1]) || symp(h, g[2]) || inL(h)) continue;
                            bool dup = false;  // h in span(L, chosen_i) for some i?
                            for (auto& d : chosen) for (int m = 1; m < 3 && !dup; ++m) { Vec8 diff; for (int j = 0; j < 8; ++j) diff[j] = ((h[j] - m * d[j]) % 3 + 3) % 3; if (inL(diff)) dup = true; }
                            if (!dup) chosen.push_back(h);
                        }
                        dirs = chosen;
                    }
                    const auto& t = vz ? q[2] : q[1];
                    std::vector<C> tc2(81); for (int y = 0; y < 81; ++y) tc2[y] = toc(t[y]);
                    Inv inv = invariant_in_code(tc2, dirs);
                    std::string name = "UNKNOWN";
                    for (auto& [nm, kv] : known) if (same(inv, kv)) name = nm;
                    if (name == "UNKNOWN") {
                        ++un;
                        std::lock_guard<std::mutex> lk(mu);
                        std::cout << "UNKNOWN invariant:"; for (auto& a : inv) std::cout << " (" << a[0] << "," << a[1] << "," << a[2] << ")"; std::cout << "\n";
                    }
                    std::string ratio;
                    if (vz) ratio = "(0:1)"; else if (wz) ratio = "(1:0)";
                    else { int i0 = 0; while (zero(q[1][i0])) ++i0; C r = toc(q[2][i0]) / toc(q[1][i0]);
                        std::ostringstream os; os << "b/a=" << std::lround(r.real() * 1000) / 1000.0 << (std::lround(r.imag() * 1000) >= 0 ? "+" : "") << std::lround(r.imag() * 1000) / 1000.0 << "i"; ratio = os.str(); }
                    ++oc[name]; ++orr[name][ratio];
                }
            }
            std::lock_guard<std::mutex> lk(mu);
            compatible += cp; unknown += un; total_codes += tc;
            for (auto& [k, v] : oc) orbit_codes[k] += v;
            for (auto& [k, m] : orr) for (auto& [r, v] : m) orbit_ratios[k][r] += v;
        });
    for (auto& t : pool) t.join();
    std::cout << "codes examined: " << total_codes << " (expected 24796800)\ncompatible codes: " << compatible << "\nunknown: " << unknown << "\n";
    for (auto& [k, v] : orbit_codes) {
        std::cout << k << ": " << v << " codes\n";
        for (auto& [r, c] : orbit_ratios[k]) std::cout << "    ratio " << r << ": " << c << "\n";
    }
}
