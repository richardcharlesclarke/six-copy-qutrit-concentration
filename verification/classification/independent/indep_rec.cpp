// Independent re-implementation of the per-orbit recursion (Eq. 3.5) and leaf
// enumeration.  Differences from exact_targets.cpp on purpose: direction
// representatives (first nonzero of (r,s) concatenated equals 1), pivot = LAST
// nonzero coordinate, u tracked as a full column, own orbit generation with
// generators F, S=diag(1,1,w), X and paper representatives, own ray
// normal form (reduced fractions of t_i / t_p).
#include <array>
#include <atomic>
#include <cstdio>
#include <map>
#include <numeric>
#include <stdexcept>
#include <thread>
#include <vector>
#include <cstdlib>
using namespace std;
struct E { long a = 0, b = 0; };
static inline E add(E x, E y) { return {x.a + y.a, x.b + y.b}; }
static inline E sub(E x, E y) { return {x.a - y.a, x.b - y.b}; }
static inline E mul(E x, E y) { return {x.a * y.a - x.b * y.b, x.a * y.b + x.b * y.a - x.b * y.b}; }
static inline E cj(E x) { return {x.a - x.b, -x.b}; }
static inline long nrm(E x) { return x.a * x.a - x.a * x.b + x.b * x.b; }
static inline bool z(E x) { return x.a == 0 && x.b == 0; }
static inline E wp(int e) { e = ((e % 3) + 3) % 3; return e == 0 ? E{1, 0} : e == 1 ? E{0, 1} : E{-1, -1}; }
static const int P3[6] = {1, 3, 9, 27, 81, 243};
static inline int dg(int v, int i) { return v / P3[i] % 3; }
struct Row { E u, v, w; };
using RayKey = array<long, 12>;  // (num_a, num_b, den) style: for each coord: a_num, a_den, b_num, b_den
RayKey raykey(const E t[3]) {
    int p = 0; while (z(t[p])) ++p;
    E c = cj(t[p]); long N = nrm(t[p]);
    RayKey k{};
    for (int i = 0; i < 3; ++i) {
        E q = mul(t[i], c);
        long ga = gcd(labs(q.a), N), gb = gcd(labs(q.b), N);
        k[4 * i] = q.a / ga; k[4 * i + 1] = N / ga; k[4 * i + 2] = q.b / gb; k[4 * i + 3] = N / gb;
    }
    return k;
}
map<RayKey, int> orb;  // ray -> orbit index
vector<int> orbsize;
void gen_orbit(array<E, 3> t, int idx) {
    vector<array<E, 3>> fr{t}; map<RayKey, bool> seen; seen[raykey(t.data())] = true;
    while (!fr.empty()) {
        vector<array<E, 3>> nx;
        for (auto& s : fr) {
            array<E, 3> a{}, b{}, c{};
            for (int y = 0; y < 3; ++y) for (int x = 0; x < 3; ++x) a[y] = add(a[y], mul(wp(x * y), s[x]));
            b = s; b[2] = mul(wp(1), s[2]);
            for (int x = 0; x < 3; ++x) c[(x + 1) % 3] = s[x];
            for (auto& n : {a, b, c}) { auto k = raykey(n.data()); if (!seen.count(k)) { seen[k] = true; nx.push_back(n); } }
        }
        fr.swap(nx);
    }
    for (auto& [k, _] : seen) { if (orb.count(k)) throw logic_error("overlap"); orb[k] = idx; }
    orbsize.push_back(int(seen.size()));
}
constexpr int NO = 7;  // 0..5 nonstab, 6 stab
using Score = array<long, NO>;
struct Dir { array<int, 4> r, s; bool diag; int piv; };
vector<Dir> dirs[5];
void make_dirs(int n) {
    int tot = 1; for (int i = 0; i < 2 * n; ++i) tot *= 3;
    for (int code = 1; code < tot; ++code) {
        int c = code; array<int, 8> v{}; for (int i = 0; i < 2 * n; ++i) { v[i] = c % 3; c /= 3; }
        int f = 0; while (v[f] == 0) ++f; if (v[f] != 1) continue;
        Dir d{}; bool rz = true;
        for (int i = 0; i < n; ++i) { d.r[i] = v[i]; d.s[i] = v[n + i]; if (v[i]) rz = false; }
        d.diag = rz; d.piv = -1;
        for (int i = 0; i < n; ++i) if ((rz ? d.s[i] : d.r[i]) != 0) d.piv = i;  // last nonzero
        dirs[n].push_back(d);
    }
    if ((int)dirs[n].size() != (P3[n] * P3[n] - 1) / 2) throw logic_error("dir count");
}
// child of state (3^n rows) for direction d and outcome j
void child(const vector<Row>& st, int n, const Dir& d, int j, vector<Row>& out) {
    int m = P3[n - 1]; out.assign(m, Row{});
    int sr = 0; for (int i = 0; i < n; ++i) sr += d.s[i] * d.r[i]; sr %= 3;
    for (int ch = 0; ch < m; ++ch) {
        int x[4]; int k = 0;
        for (int i = 0; i < n; ++i) x[i] = (i == d.piv) ? 0 : dg(ch, k++);
        if (d.diag) {
            int sx = 0; for (int i = 0; i < n; ++i) sx += d.s[i] * x[i];
            // choose pivot value so that s.x = j
            int sp = d.s[d.piv]; int val = (((j - sx) % 3 + 3) % 3) * sp % 3;  // sp^{-1} = sp in F3
            x[d.piv] = val;
            int id = 0; for (int i = 0; i < n; ++i) id += x[i] * P3[i];
            out[ch] = st[id];
        } else {
            int sb = 0; for (int i = 0; i < n; ++i) sb += d.s[i] * x[i]; sb %= 3;
            Row acc{};
            for (int t = 0; t < 3; ++t) {
                int id = 0; for (int i = 0; i < n; ++i) id += ((x[i] + t * d.r[i]) % 3) * P3[i];
                E ph = wp(t * (j - sb) - (t * (t - 1) / 2) * sr);
                acc.u = add(acc.u, mul(ph, st[id].u)); acc.v = add(acc.v, mul(ph, st[id].v)); acc.w = add(acc.w, mul(ph, st[id].w));
            }
            out[ch] = acc;
        }
    }
}
struct Stats { long long leaves = 0, compat = 0, unknown = 0; array<long long, NO> per{}; };
Score leafscore(const vector<Row>& L, Stats& S) {
    Score sc{}; ++S.leaves;
    for (auto& r : L) if (!z(r.u)) return sc;
    bool vz = true, wz = true; for (auto& r : L) { if (!z(r.v)) vz = false; if (!z(r.w)) wz = false; }
    if (vz && wz) return sc;
    for (int i = 0; i < 3; ++i) for (int k = i + 1; k < 3; ++k) if (!z(sub(mul(L[i].v, L[k].w), mul(L[k].v, L[i].w)))) return sc;
    ++S.compat;
    E t[3]; for (int i = 0; i < 3; ++i) t[i] = vz ? L[i].w : L[i].v;
    auto it = orb.find(raykey(t)); if (it == orb.end()) { ++S.unknown; return sc; }
    long T1 = 0; for (auto& r : L) T1 += 3 * nrm(r.v) + 2 * nrm(r.w);
    sc[it->second] = T1; ++S.per[it->second];
    return sc;
}
Score best(const vector<Row>& st, int n, Stats& S);
Score dirscore(const vector<Row>& st, int n, const Dir& d, Stats& S) {
    Score tot{}; vector<Row> c;
    for (int j = 0; j < 3; ++j) {
        child(st, n, d, j, c);
        Score sub = (n == 2) ? leafscore(c, S) : best(c, n - 1, S);
        for (int k = 0; k < NO; ++k) tot[k] += sub[k];
    }
    if (d.diag) for (auto& x : tot) x *= 3;
    return tot;
}
Score best(const vector<Row>& st, int n, Stats& S) {
    Score b{};
    for (auto& d : dirs[n]) { auto s = dirscore(st, n, d, S); for (int k = 0; k < NO; ++k) b[k] = max(b[k], s[k]); }
    return b;
}
int main() {
    for (int n = 2; n <= 4; ++n) make_dirs(n);
    const char* nm[NO] = {"Norrell", "Strange", "O108a", "O108b", "O72-", "O72+", "stab"};
    gen_orbit({E{0, 0}, E{1, 0}, E{1, 0}}, 0);
    gen_orbit({E{0, 0}, E{1, 0}, E{-1, 0}}, 1);
    gen_orbit({E{2, 0}, E{1, 0}, E{1, 0}}, 2);
    gen_orbit({E{1, 0}, E{1, 0}, E{-1, 0}}, 3);
    gen_orbit({E{0, 0}, E{1, 2}, E{1, 0}}, 4);
    gen_orbit({E{0, 0}, E{-1, -2}, E{1, 0}}, 5);
    gen_orbit({E{1, 0}, E{0, 0}, E{0, 0}}, 6);
    for (int k = 0; k < NO; ++k) printf("orbit %s size %d\n", nm[k], orbsize[k]);
    // root: rows indexed by (a,b,c,d) digits; word (0,a,b,c,d,-sum)
    vector<Row> root(81);
    for (int pt = 0; pt < 81; ++pt) {
        int cnt[3] = {1, 0, 0}, s = 0;
        for (int i = 0; i < 4; ++i) { cnt[dg(pt, i)]++; s += dg(pt, i); }
        cnt[(3 - s % 3) % 3]++;
        if (pt == 0) root[pt].u = {1, 0};
        for (int l = 0; l < 3; ++l) {
            if (cnt[l] == 0 && cnt[(l + 1) % 3] == 3) root[pt].v = wp(-l);
            if (cnt[l] == 4) root[pt].w = wp(-l);
        }
    }
    int N = dirs[4].size(); vector<Score> per(N); vector<Stats> st(N);
    atomic<int> nx{0}; vector<thread> pool;
    for (unsigned t = 0; t < thread::hardware_concurrency(); ++t)
        pool.emplace_back([&] { for (int i; (i = nx++) < N;) per[i] = dirscore(root, 4, dirs[4][i], st[i]); });
    for (auto& th : pool) th.join();
    Stats all; for (auto& s : st) { all.leaves += s.leaves; all.compat += s.compat; all.unknown += s.unknown; for (int k = 0; k < NO; ++k) all.per[k] += s.per[k]; }
    printf("leaves %lld compatible %lld unknown %lld\n", all.leaves, all.compat, all.unknown);
    for (int k = 0; k < NO; ++k) printf("  %s compatible leaves %lld\n", nm[k], all.per[k]);
    for (int k = 0; k < 6; ++k) {
        map<long, array<int, 2>> h; for (int i = 0; i < N; ++i) h[per[i][k]][dirs[4][i].diag ? 0 : 1]++;
        printf("== %s: best %ld ; histogram (score diag nondiag):", nm[k], h.rbegin()->first);
        for (auto& [s, c] : h) printf(" [%ld %d %d]", s, c[0], c[1]);
        printf("\n");
    }
}
