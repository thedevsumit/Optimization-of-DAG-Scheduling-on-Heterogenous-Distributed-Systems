// =============================================================================
// common.hpp  --  Shared Problem Model, DAG Structure, EST Slot-Insertion
//                 Helpers, Verifier, and Declarations for All 8 Algorithms
//                 (Assigned to Student 3 alongside ppts.cpp)
// =============================================================================
#ifndef COMMON_HPP
#define COMMON_HPP

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <numeric>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <string>
#include <utility>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;

static const double INF = 1e18;
static const double PI_ = 3.14159265358979323846;
static const int MAXP = 32;

// ----------------------------------------------------------------------------
// Deterministic Portable RNG
// ----------------------------------------------------------------------------
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9E3779B97F4A7C15ULL;
    x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
    x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

struct Rng {
    mt19937_64 g;
    explicit Rng(uint64_t s) : g(s) {}
    double u01() { return (g() >> 11) * (1.0 / 9007199254740992.0); }
    double uni(double a, double b) { return a + (b - a) * u01(); }
    int ri(int a, int b) { return a + (int)(u01() * (b - a + 1)); }
    double nrm(double m, double s) {
        double u1 = max(u01(), 1e-300), u2 = u01();
        return m + s * sqrt(-2.0 * log(u1)) * cos(2.0 * PI_ * u2);
    }
    double tn(double m, double s, double lo) {
        for (int k = 0; k < 100; ++k) {
            double x = nrm(m, s);
            if (x >= lo) return x;
        }
        return lo;
    }
    template <class T>
    const T& pick(const vector<T>& v) {
        return v[(size_t)ri(0, (int)v.size() - 1)];
    }
};

// ----------------------------------------------------------------------------
// Problem Model [P Sec. 3]
// ----------------------------------------------------------------------------
struct Edge {
    int to;
    double data_vol;
};

struct DAG {
    int V = 0, P = 0;
    long long E = 0;
    string type;
    vector<vector<Edge>> adj;
    vector<vector<pair<int, double>>> rev_adj;
    vector<vector<double>> W;       // V x P  (WCET matrix)
    vector<double> L;               // P      (startup cost)
    vector<vector<double>> B;       // P x P  (bandwidth)
    vector<int> topo;               // deterministic topological order
    double avgL = 0, avgB = 1;
    int entry = -1, exit_ = -1;

    inline double comm_cost(int pm, int pn, double data_vol) const {
        if (pm == pn) return 0.0;
        return L[pm] + data_vol / B[pm][pn];
    }
    inline double avg_comm_cost(double data_vol) const {
        if (P <= 1) return 0.0;
        return avgL + data_vol / avgB;
    }

    void finalize() {
        rev_adj.assign(V, {});
        E = 0;
        vector<int> indeg(V, 0);
        for (int u = 0; u < V; ++u) {
            for (auto& e : adj[u]) {
                rev_adj[e.to].push_back({u, e.data_vol});
                indeg[e.to]++;
                ++E;
            }
        }
        priority_queue<int, vector<int>, greater<int>> pq;
        for (int u = 0; u < V; ++u)
            if (indeg[u] == 0) pq.push(u);
        topo.clear();
        while (!pq.empty()) {
            int u = pq.top();
            pq.pop();
            topo.push_back(u);
            for (auto& e : adj[u])
                if (--indeg[e.to] == 0) pq.push(e.to);
        }
        if ((int)topo.size() != V) {
            fprintf(stderr, "FATAL: generated graph has a cycle\n");
            exit(2);
        }
        int ne = 0, nx = 0;
        for (int u = 0; u < V; ++u) {
            if (rev_adj[u].empty()) { entry = u; ++ne; }
            if (adj[u].empty()) { exit_ = u; ++nx; }
        }
        if (ne != 1 || nx != 1) {
            fprintf(stderr, "FATAL: need single entry/exit (got %d/%d)\n", ne, nx);
            exit(2);
        }
        avgL = accumulate(L.begin(), L.end(), 0.0) / P;
        double s = 0;
        int c = 0;
        for (int i = 0; i < P; ++i)
            for (int j = 0; j < P; ++j)
                if (i != j) { s += B[i][j]; ++c; }
        avgB = c ? s / c : 1.0;
    }
};

struct ScheduleResult {
    double makespan = INF;
    vector<int> proc;
    vector<double> ast, aft;
    long long nodes = 0;
};

// Strict Verifier: execution length, precedence + communication, processor non-overlap
static inline bool verify_schedule(const DAG& g, const ScheduleResult& res) {
    if ((int)res.proc.size() != g.V || (int)res.ast.size() != g.V || (int)res.aft.size() != g.V)
        return false;
    double max_aft = 0.0;
    for (int u = 0; u < g.V; ++u) {
        int pu = res.proc[u];
        if (pu < 0 || pu >= g.P) return false;
        double tol = 1e-6 * max(1.0, res.aft[u]);
        if (fabs((res.aft[u] - res.ast[u]) - g.W[u][pu]) > tol) return false;
        if (res.ast[u] < -tol) return false;
        for (auto& pr : g.rev_adj[u]) {
            double req = res.aft[pr.first] + g.comm_cost(res.proc[pr.first], pu, pr.second);
            if (res.ast[u] + tol < req) return false;
        }
        max_aft = max(max_aft, res.aft[u]);
    }
    for (int p = 0; p < g.P; ++p) {
        vector<pair<double, double>> iv;
        for (int u = 0; u < g.V; ++u)
            if (res.proc[u] == p) iv.push_back({res.ast[u], res.aft[u]});
        sort(iv.begin(), iv.end());
        for (size_t i = 1; i < iv.size(); ++i)
            if (iv[i].first + 1e-6 * max(1.0, iv[i].first) < iv[i - 1].second)
                return false;
    }
    return fabs(max_aft - res.makespan) <= 1e-6 * max(1.0, max_aft);
}

// SLR Denominator [P Eq. 6]: sum of min-WCET along the critical path
static inline double compute_cp_min(const DAG& g) {
    vector<double> dp(g.V, 0.0);
    for (int t = g.V - 1; t >= 0; --t) {
        int u = g.topo[t];
        double mw = *min_element(g.W[u].begin(), g.W[u].end());
        double mc = 0.0;
        for (auto& e : g.adj[u]) mc = max(mc, dp[e.to]);
        dp[u] = mw + mc;
    }
    return max(1.0, *max_element(dp.begin(), dp.end()));
}

static inline double compute_seq(const DAG& g) {
    double best = INF;
    for (int p = 0; p < g.P; ++p) {
        double s = 0;
        for (int u = 0; u < g.V; ++u) s += g.W[u][p];
        best = min(best, s);
    }
    return best;
}

static inline vector<int> get_valid_task_order(const DAG& g, const vector<double>& rank) {
    vector<int> in_deg(g.V, 0);
    for (int u = 0; u < g.V; ++u)
        for (auto& e : g.adj[u]) in_deg[e.to]++;
    vector<int> ready;
    for (int u = 0; u < g.V; ++u)
        if (in_deg[u] == 0) ready.push_back(u);
    vector<int> order;
    order.reserve(g.V);
    while (!ready.empty()) {
        auto it = max_element(ready.begin(), ready.end(), [&](int a, int b) {
            if (fabs(rank[a] - rank[b]) > 1e-12) return rank[a] < rank[b];
            return a > b;
        });
        int u = *it;
        ready.erase(it);
        order.push_back(u);
        for (auto& e : g.adj[u])
            if (--in_deg[e.to] == 0) ready.push_back(e.to);
    }
    return order;
}

// ----------------------------------------------------------------------------
// EST & Slot-Insertion Helpers
// ----------------------------------------------------------------------------
typedef vector<vector<pair<double, double>>> Slots;

static inline double data_ready_time(const DAG& g, int u, int p,
                                     const vector<int>& proc, const vector<double>& aft) {
    double r = 0.0;
    for (auto& pr : g.rev_adj[u]) {
        double a = aft[pr.first] + g.comm_cost(proc[pr.first], p, pr.second);
        if (a > r) r = a;
    }
    return r;
}

static inline double est_append(const DAG& g, int u, int p, const Slots& s,
                                const vector<int>& proc, const vector<double>& aft) {
    double avail = s[p].empty() ? 0.0 : s[p].back().second;
    return max(avail, data_ready_time(g, u, p, proc, aft));
}

static inline double est_insertion_from(const vector<pair<double, double>>& v, double ready, double dur) {
    size_t n = v.size();
    if (n == 0 || v[n - 1].second <= ready) return ready;
    size_t lo = 0, hi = n;
    while (lo < hi) {
        size_t mid = (lo + hi) >> 1;
        if (v[mid].second <= ready) lo = mid + 1; else hi = mid;
    }
    double prev_end = ready;
    for (size_t i = lo; i < n; ++i) {
        if (v[i].second <= prev_end) continue;
        if (v[i].first - prev_end >= dur - 1e-9) return prev_end;
        prev_end = v[i].second;
    }
    return prev_end;
}

static inline double est_insertion(const DAG& g, int u, int p, const Slots& s,
                                   const vector<int>& proc, const vector<double>& aft) {
    return est_insertion_from(s[p], data_ready_time(g, u, p, proc, aft), g.W[u][p]);
}

static inline int insert_slot(vector<pair<double, double>>& slots, double est, double eft) {
    auto it = lower_bound(slots.begin(), slots.end(), make_pair(est, eft));
    int idx = (int)(it - slots.begin());
    slots.insert(it, make_pair(est, eft));
    return idx;
}

static inline void init_result(ScheduleResult& r, int V) {
    r.proc.assign(V, 0);
    r.ast.assign(V, 0);
    r.aft.assign(V, 0);
}

static inline void finish_result(ScheduleResult& r) {
    r.makespan = *max_element(r.aft.begin(), r.aft.end());
}

static inline ScheduleResult list_schedule_by_eft_like(const DAG& g, const vector<int>& order,
                                                       const vector<vector<double>>* bonus,
                                                       bool use_insertion = true) {
    ScheduleResult res;
    init_result(res, g.V);
    Slots slots(g.P);
    for (int u : order) {
        int bp = 0;
        double bkey = INF, beft = INF, best = 0;
        for (int p = 0; p < g.P; ++p) {
            double est = use_insertion ? est_insertion(g, u, p, slots, res.proc, res.aft)
                                       : est_append(g, u, p, slots, res.proc, res.aft);
            double eft = est + g.W[u][p];
            double key = eft + (bonus ? (*bonus)[u][p] : 0.0);
            if (key < bkey - 1e-12 || (fabs(key - bkey) <= 1e-12 && eft < beft)) {
                bkey = key;
                beft = eft;
                best = est;
                bp = p;
            }
        }
        res.proc[u] = bp;
        res.ast[u] = best;
        res.aft[u] = beft;
        insert_slot(slots[bp], best, beft);
    }
    res.nodes = g.V;
    finish_result(res);
    return res;
}

// ----------------------------------------------------------------------------
// HMDS Engine Configuration & Declaration (Used by HMDS_Bl and HMDS)
// ----------------------------------------------------------------------------
struct Cfg {
    int ops;            // processor choices per task (1 for HMDS_Bl, 2 for HMDS)
    double lambda;      // OEFT degradation bound (%)
    double delta;       // precedence-repair constant ([P] delta = 0.1)
    long long capT;     // node budget multiplier (capT * |V|)
};

struct HMDSEngine {
    const DAG& g;
    Cfg c;
    vector<vector<double>> pft;
    vector<double> key;
    vector<int> order;
    Slots slots;
    vector<int> proc;
    vector<double> ast, aft;
    double msl = INF;
    bool firstDone = false, stop = false;
    long long nodes = 0, budget = 0;
    ScheduleResult best;
    double deadline_us = -1.0;
    chrono::steady_clock::time_point t_begin;

    HMDSEngine(const DAG& g_, const Cfg& c_) : g(g_), c(c_) {}
    void prepare();
    void rec(int idx);
    ScheduleResult run();
};

// ----------------------------------------------------------------------------
// Function Declarations for the 8 Algorithms
// ----------------------------------------------------------------------------
// Student 1:
ScheduleResult run_HEFT(const DAG& g);
ScheduleResult run_PALG(const DAG& g);

// Student 2:
ScheduleResult run_PEFT(const DAG& g);
ScheduleResult run_PSLS(const DAG& g);

// Student 3:
ScheduleResult run_PPTS(const DAG& g);

// Student 4:
Cfg cfg_hmds_bl(long long cap);
Cfg cfg_hmds(long long cap);
ScheduleResult run_HMDS_Bl(const DAG& g, long long capT);
ScheduleResult run_HMDS(const DAG& g, long long capT, double deadline_us = -1.0);

// Student 5:
ScheduleResult run_CPA_HS(const DAG& g, long long capT, int ops_base = 2, double lam_base = 5.0);

#endif // COMMON_HPP
