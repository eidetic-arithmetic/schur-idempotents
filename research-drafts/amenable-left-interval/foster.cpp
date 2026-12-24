// One extension of a cubic graph with a prescribed group action.
// Vertices are numbered in discovery order. Slot p=3*u+i has frame
// B_p=g_u a^i. An edge entry (q,x) means B_p t x = B_q.
// Build as a shared library using the command in foster.py.
#include <algorithm>
#include <cassert>
#include <numeric>
#include <vector>
using namespace std;

namespace {
struct Pair {
    int v, x;
};
struct Link {
    int p, q, x;
};
using Output = void (*)(int, const int *);
struct Dsu {
    vector<int> par;
    explicit Dsu(int n) : par(n, -1) {}
    int find(int a) { return par[a] < 0 ? a : par[a] = find(par[a]); }
    void join(int a, int b) {
        if (a < 0 || b < 0) return; // no constraint
        a = find(a);
        b = find(b);
        if (a == b) return;
        if (par[a] > par[b]) swap(a, b);
        par[a] += par[b];
        par[b] = a;
    }
};
struct Extension {
    bool even;
    int m, k1, a[3], h[48][48], iv[48], f[16], rev[16];
    Pair split[48];
    vector<Pair> E;
    vector<int> stub, loc;
    int w, x0, x1;
    Output emit;
    int count = 0;
    Extension(bool e, int n, const int *data, int slots, const int *edges, Output out)
        : even(e), m(n), E(slots), loc(slots, -1), emit(out) {
        assert(m > 0 && m <= 16 && slots % 3 == 0);
        for (int p = 0; p < slots; ++p)
            E[p] = {edges[2 * p], edges[2 * p + 1]};
        for (int b = 0; b < 3 * m; ++b)
            for (int c = 0; c < 3 * m; ++c)
                h[b][c] = *data++;
        for (int b = 0; b < 3 * m; ++b)
            iv[b] = *data++;
        for (int b = 0; b < m; ++b)
            f[b] = *data++;
        k1 = iv[*data++]; // t^(-2)
        a[0] = 0;
        a[1] = *data++;
        a[2] = iv[a[1]];
        for (int i = 0; i < 3; ++i)
            for (int l = 0; l < m; ++l)
                split[h[a[i]][l]] = {i, l};
        for (int l = 0; l < m; ++l)
            rev[l] = h[f[iv[l]]][k1];
        for (int p = 0; p < slots; ++p)
            if (E[p].v < 0) {
                loc[p] = stub.size();
                stub.push_back(p);
            }
        w = stub.size();
        x0 = even ? m : 0;
        x1 = even ? 3 * m : m;
        assert(2 + (long long)w * w * (x1 - x0) < 1000000000);
    }
    // Negative vertex ~p means the frame B_p t of an unfilled slot.
    Pair step(int u, int l) const { // g_u l t
        auto [i, z] = split[l];
        int p = 3 * u + i;
        auto [q, y] = E[p];
        if (q < 0) return {~p, f[z]};
        return {q / 3, h[h[a[q % 3]][iv[y]]][f[z]]};
    }
    vector<Pair> develop(Pair root) const {
        vector<Pair> T(E.size());
        T[0] = root;
        for (int v = 1; v < int(E.size()) / 3; ++v) {
            // The first assigned slot into v is slot zero of v,
            // with identity label in the forward direction.
            int p = E[3 * v].v;
            assert(p >= 0 && p / 3 < v && E[p].x == 0);
            auto [u, l] = T[3 * (p / 3)];
            assert(u >= 0);
            T[3 * v] = step(u, h[l][a[p % 3]]);
        }
        for (int p = 0; p < int(E.size()); p += 3) {
            auto [u, l] = T[p];
            for (int i = 1; i < 3; ++i)
                T[p + i] = {u, h[l][a[i]]};
        }
        return T;
    }

    // Boolean numbers 0,1 mean false,true. -1 means no test.
    int id(int p, int q, int x) const {
        if (p / 3 == q / 3) return 0;
        assert(loc[p] >= 0 && loc[q] >= 0 && x0 <= x && x < x1);
        if (p > q) {
            swap(p, q);
            x = even ? iv[x] : rev[x];
        }
        return 2 + (loc[p] * w + loc[q]) * (x1 - x0) + x - x0;
    }
    int edge(int p, int q, int x) const {
        if (E[p].v >= 0) return E[p].v == q && E[p].x == x;
        if (E[q].v >= 0 || even) return 0;
        return id(p, q, x);
    }
    int match(int u, int z, int v, int y) const { // g_u z = g_v y
        if (u == v) return z == y;
        if (u < v) {
            swap(u, v);
            swap(z, y);
        }
        if (v >= 0) return 0;
        int l = h[z][iv[y]];
        if (u >= 0) {
            if (even) return 0;
            auto [i, t] = split[l];
            return edge(~v, 3 * u + i, iv[t]);
        }
        if (!even) return -1;
        return l < m ? 0 : id(~u, ~v, l);
    }
    // Translate B_p t x = B_q (old edge or odd candidate) or
    // B_p t x = B_q t (even candidate).
    int move_link(const vector<Pair> &T, int p, int q, int x, bool two) const {
        auto [u, l] = T[p];
        auto [v, r] = T[q];
        if (u < 0) {
            if (v < 0) return -1;
            swap(u, v);
            swap(l, r);
            x = two ? iv[x] : rev[x];
        }
        if (!two && v >= 0) {
            auto [i, z] = split[l];
            auto [j, y] = split[r];
            return edge(3 * u + i, 3 * v + j, h[h[f[z]][x]][iv[y]]);
        }
        auto [b, z] = step(u, l);
        if (!two) return match(b, h[z][x], v, r);
        if (v >= 0) {
            auto [c, y] = step(v, r);
            return match(b, h[z][x], c, y);
        }
        if (b < 0) return -1;
        auto [c, y] = step(b, h[z][x]);
        return match(c, h[y][k1], v, r);
    }

    vector<vector<Link>> comp;
    vector<int> cls;
    vector<vector<Pair>> adj;
    vector<int> chosen;
    vector<int> marked;
    int which(int i) const { return i == 0 ? 0 : cls[i]; }
    bool add(int j, int low) {
        if (j == 0) return false;
        if (marked[j]) return true;
        if (j < low) return false;
        marked[j] = 1;
        chosen.push_back(j);
        // Add the whole class, then enforce disjointness or triple consistency.
        for (auto [p, q, x] : comp[j]) {
            adj[p].push_back({q, x});
            adj[q].push_back({p, even ? iv[x] : rev[x]});
        }
        for (auto [p, q, x] : comp[j])
            for (int u : {p, q}) {
                if (adj[u].size() > size_t(even ? 2 : 1)) return false;
                if (adj[u].size() == 2) {
                    auto [v, y] = adj[u][0];
                    auto [w1, z] = adj[u][1];
                    int r = h[iv[y]][z];
                    if (r < m || !add(which(id(v, w1, r)), low)) return false;
                }
            }
        return true;
    }
    void undo(size_t size) {
        while (chosen.size() > size) {
            int j = chosen.back();
            chosen.pop_back();
            marked[j] = 0;
            for (auto [p, q, x] : comp[j]) {
                adj[p].pop_back();
                adj[q].pop_back();
            }
        }
    }
    void extend() {
        vector<Pair> F = E;
        auto link = [&](int p, int q, int x) {
            assert(F[p].v < 0 && F[q].v < 0);
            F[p] = {q, x};
            F[q] = {p, rev[x]};
        };
        if (even) {
            for (int p : stub)
                if (F[p].v < 0) {
                    int s = F.size();
                    F.resize(s + 3, {-1, 0});
                    link(p, s, 0);
                    for (auto [q, x] : adj[p]) {
                        auto [i, z] = split[x];
                        link(q, s + i, iv[z]);
                    }
                }
        } else {
            for (int p : stub)
                for (auto [q, x] : adj[p])
                    if (p < q) link(p, q, x);
        }
        vector<int> a;
        for (auto [q, x] : F) {
            a.push_back(q);
            a.push_back(x);
        }
        emit(F.size(), a.data());
        ++count;
    }
    void enumerate(const vector<int> &active, int start) {
        extend();
        auto size = chosen.size();
        for (int l = start; l < int(active.size()); ++l) {
            int i = active[l];
            if (!marked[i] && add(i, i)) enumerate(active, l + 1);
            undo(size);
        }
    }
    void run() {
        int N = 2 + w * w * (x1 - x0);
        Dsu d(N);
        vector<Pair> roots = {{0, a[1]}, step(0, 0)};
        for (int x = 1; x < m; ++x)
            roots.push_back({0, x});
        for (auto g : roots) {
            auto T = develop(g);
            for (int p = 0; p < int(E.size()); ++p) {
                auto [q, x] = E[p];
                if (q > p) d.join(1, move_link(T, p, q, x, false));
            }
            if (d.find(1) == d.find(0)) return;
            for (int p : stub)
                for (int q : stub)
                    if (p / 3 < q / 3)
                        for (int x = x0; x < x1; ++x)
                            d.join(id(p, q, x), move_link(T, p, q, x, even));
            if (d.find(1) == d.find(0)) return;
        }
        cls.assign(N, 0);
        vector<int> num(N, -1);
        comp.resize(2);
        num[d.find(0)] = 0;
        num[d.find(1)] = 1;
        for (int p : stub)
            for (int q : stub)
                if (p / 3 < q / 3)
                    for (int x = x0; x < x1; ++x) {
                        int b = id(p, q, x);
                        int &v = num[d.find(b)];
                        if (v < 0) {
                            v = comp.size();
                            comp.emplace_back();
                        }
                        cls[b] = v;
                        if (v > 0) comp[v].push_back({p, q, x});
                    }
        marked.resize(comp.size(), 0);
        adj.resize(E.size());
        if (!add(1, 1)) return;
        vector<int> active;
        auto size = chosen.size();
        for (int j = 2; j < int(comp.size()); ++j) {
            if (!marked[j] && add(j, 1)) active.push_back(j);
            undo(size);
        }
        enumerate(active, 0);
    }
};
} // namespace
extern "C" int layer(int even, int m, const int *data, int n, const int *edges, Output emit) {
    Extension ext(even, m, data, n, edges, emit);
    ext.run();
    return ext.count;
}
