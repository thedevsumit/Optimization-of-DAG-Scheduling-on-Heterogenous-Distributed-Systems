// =============================================================================
// main_bench.cpp  --  DAG Generators (Random, Gaussian Elimination, Epigenomics),
//                     Benchmark Harness for 8 Algorithms, Experiments 4-6,
//                     and Paper-Style Statistical Reporting
//                     Assigned to: Student 5 (alongside cpa_hs.cpp)
// =============================================================================
#include "common.hpp"

static double P_ADJ = 0.25;    // extra edge probability between adjacent levels
static double P_SKIP = 0.08;   // edge probability skipping one level
static long long g_cpaCap = -1; // optional separate search budget for CPA-HS (--cpa-capT)

// ----------------------------------------------------------------------------
// Strictly 8 Algorithms Registry
// ----------------------------------------------------------------------------
enum {
    A_HEFT, A_PEFT, A_PALG, A_PPTS, A_PSLS,
    A_HMDSBL, A_HMDS, A_CPAHS,
    NALG
};
static const char* ANAME[NALG] = {
    "HEFT", "PEFT", "PALG", "PPTS", "PSLS",
    "HMDS_Bl", "HMDS", "CPA_HS"
};

// ----------------------------------------------------------------------------
// Generators [P Sec. 5.1]
// ----------------------------------------------------------------------------
struct CostParams { double wdag, sigma, beta, ccr, B, startup; };

static void populate_costs(DAG& g, int P, const CostParams& cp, Rng& r) {
    g.P = P;
    g.W.assign(g.V, vector<double>(P));
    double tot = 0;
    for (int u = 0; u < g.V; ++u) {
        double wbar = r.tn(cp.wdag, cp.sigma, 1.0);
        for (int p = 0; p < P; ++p) {
            g.W[u][p] = r.tn(wbar, cp.beta * wbar, 1.0);
            tot += g.W[u][p];
        }
    }
    double f = (double)g.V * P * cp.wdag / tot;
    for (auto& row : g.W)
        for (auto& x : row) x *= f;

    g.L.assign(P, cp.startup);
    g.B.assign(P, vector<double>(P, INF));
    double sb = 0;
    int cnt = 0;
    for (int p = 0; p < P; ++p)
        for (int q = p + 1; q < P; ++q) {
            double b = r.tn(cp.B, 0.2 * cp.B, 0.2 * cp.B);
            g.B[p][q] = g.B[q][p] = b;
            sb += b;
            ++cnt;
        }
    if (cnt) {
        double fb = cp.B * cnt / sb;
        for (int p = 0; p < P; ++p)
            for (int q = 0; q < P; ++q)
                if (p != q) g.B[p][q] *= fb;
    }

    double dataDag = cp.ccr * cp.wdag * cp.B;
    long long ne = 0;
    double sd = 0;
    for (auto& a : g.adj)
        for (auto& e : a) {
            e.data_vol = r.tn(dataDag, 0.2 * dataDag, 0.1 * dataDag);
            sd += e.data_vol;
            ++ne;
        }
    if (ne) {
        double fd = dataDag * ne / sd;
        for (auto& a : g.adj)
            for (auto& e : a) e.data_vol *= fd;
    }
    g.finalize();
}

static void build_adj(DAG& g, int V, const set<pair<int, int>>& edges) {
    g.V = V;
    g.adj.assign(V, {});
    for (auto& e : edges) g.adj[e.first].push_back({e.second, 1.0});
}

static DAG gen_random(int V, int P, double alpha, const CostParams& cp, Rng& r) {
    int inner = V - 2;
    double meanH = sqrt((double)inner) / alpha, meanW = alpha * sqrt((double)inner);
    int H = (int)lround(r.uni(1.0, max(1.0, 2.0 * meanH - 1.0)));
    H = max(1, min(H, inner));
    vector<int> sz(H);
    int sum = 0;
    for (int l = 0; l < H; ++l) {
        sz[l] = max(1, (int)lround(r.uni(1.0, max(1.0, 2.0 * meanW - 1.0))));
        sum += sz[l];
    }
    while (sum > inner) {
        int l = r.ri(0, H - 1);
        if (sz[l] > 1) { --sz[l]; --sum; }
    }
    while (sum < inner) {
        int l = r.ri(0, H - 1);
        ++sz[l];
        ++sum;
    }
    vector<vector<int>> lv(H);
    int id = 1;
    for (int l = 0; l < H; ++l)
        for (int k = 0; k < sz[l]; ++k) lv[l].push_back(id++);
    int ex = V - 1;
    set<pair<int, int>> E;
    for (int v : lv[0]) E.insert({0, v});
    for (int v : lv[H - 1]) E.insert({v, ex});
    for (int l = 1; l < H; ++l)
        for (int v : lv[l]) {
            E.insert({lv[l - 1][r.ri(0, (int)lv[l - 1].size() - 1)], v});
            for (int u : lv[l - 1])
                if (r.u01() < P_ADJ) E.insert({u, v});
            if (l >= 2)
                for (int u : lv[l - 2])
                    if (r.u01() < P_SKIP) E.insert({u, v});
        }
    vector<char> hasSucc(V, 0);
    for (auto& e : E) hasSucc[e.first] = 1;
    for (int l = 0; l + 1 < H; ++l)
        for (int u : lv[l])
            if (!hasSucc[u]) E.insert({u, lv[l + 1][r.ri(0, (int)lv[l + 1].size() - 1)]});
    DAG g;
    g.type = "Random";
    build_adj(g, V, E);
    populate_costs(g, P, cp, r);
    return g;
}

static DAG gen_gauss(int nu, int P, const CostParams& cp, Rng& r) {
    vector<vector<int>> T(nu + 2, vector<int>(nu + 2, -1));
    int id = 0;
    for (int k = 1; k <= nu - 1; ++k) {
        T[k][k] = id++;
        for (int j = k + 1; j <= nu; ++j) T[k][j] = id++;
    }
    set<pair<int, int>> E;
    for (int k = 1; k <= nu - 1; ++k) {
        for (int j = k + 1; j <= nu; ++j) E.insert({T[k][k], T[k][j]});
        if (k <= nu - 2)
            for (int j = k + 1; j <= nu; ++j)
                E.insert({T[k][j], j == k + 1 ? T[k + 1][k + 1] : T[k + 1][j]});
    }
    DAG g;
    g.type = "Gauss";
    build_adj(g, id, E);
    populate_costs(g, P, cp, r);
    return g;
}

static DAG gen_epi(int th, int P, const CostParams& cp, Rng& r) {
    int V = 4 * th + 4, merge = 1 + 4 * th;
    set<pair<int, int>> E;
    for (int i = 0; i < th; ++i) {
        int b = 1 + 4 * i;
        E.insert({0, b});
        E.insert({b, b + 1});
        E.insert({b + 1, b + 2});
        E.insert({b + 2, b + 3});
        E.insert({b + 3, merge});
    }
    E.insert({merge, merge + 1});
    E.insert({merge + 1, merge + 2});
    DAG g;
    g.type = "Epi";
    build_adj(g, V, E);
    populate_costs(g, P, cp, r);
    return g;
}

// ----------------------------------------------------------------------------
// Instances & Execution
// ----------------------------------------------------------------------------
struct Lists {
    vector<double> V{10, 20, 30, 40, 50}, alpha{0.5, 1, 2}, P{4, 8, 16, 32},
        wdag{40, 80, 120, 160, 200}, sigma{10, 20, 30}, beta{0.1, 0.25, 0.5, 0.75, 1},
        ccr{0.1, 0.5, 1, 2, 5}, B{5, 10}, nu{6, 7, 8, 9, 10}, theta{6, 7, 8, 9, 10};
};

struct Spec {
    int suite;
    int id;
    uint64_t seed;
    int shape;
    int P;
    double ccr, beta;
};

enum { S_RANDOM, S_GE, S_GELARGE, S_EPI };
static const char* SNAME[4] = {"random", "ge", "gelarge", "epi"};

struct Row {
    int suite = 0, id = 0;
    uint64_t seed = 0;
    string type;
    int V = 0;
    long long E = 0;
    int P = 0, shape = 0;
    double alpha = 0, beta = 0, ccr = 0, B = 0, wdag = 0, sigma = 0, cp = 1, seq = 1;
    double ms[NALG] = {}, rt[NALG] = {};
    long long nodes[NALG] = {};
    char ok[NALG] = {};
    bool slr_violation = false, hmds_inv_violation = false, cpahs_inv_violation = false;
};

static Row run_instance(const Spec& s, const Lists& Ls, long long capT) {
    Rng r(s.seed);
    Row row;
    row.suite = s.suite;
    row.id = s.id;
    row.seed = s.seed;
    row.shape = s.shape;
    CostParams cp;
    cp.startup = 0.0;
    DAG g;
    if (s.suite == S_RANDOM) {
        int V = (int)r.pick(Ls.V);
        double alpha = r.pick(Ls.alpha);
        int P = (int)r.pick(Ls.P);
        cp.wdag = r.pick(Ls.wdag);
        cp.sigma = r.pick(Ls.sigma);
        cp.beta = r.pick(Ls.beta);
        cp.ccr = r.pick(Ls.ccr);
        cp.B = r.pick(Ls.B);
        row.alpha = alpha;
        g = gen_random(V, P, alpha, cp, r);
    } else {
        cp.wdag = r.pick(Ls.wdag);
        cp.sigma = r.pick(Ls.sigma);
        cp.B = r.pick(Ls.B);
        cp.beta = s.beta;
        cp.ccr = s.ccr;
        g = (s.suite == S_EPI) ? gen_epi(s.shape, s.P, cp, r) : gen_gauss(s.shape, s.P, cp, r);
    }
    row.type = g.type;
    row.V = g.V;
    row.E = g.E;
    row.P = g.P;
    row.beta = cp.beta;
    row.ccr = cp.ccr;
    row.B = cp.B;
    row.wdag = cp.wdag;
    row.sigma = cp.sigma;
    row.cp = compute_cp_min(g);
    row.seq = compute_seq(g);

    ScheduleResult R[NALG];
    for (int a = 0; a < NALG; ++a) {
        auto t0 = chrono::steady_clock::now();
        switch (a) {
            case A_HEFT:   R[a] = run_HEFT(g); break;
            case A_PEFT:   R[a] = run_PEFT(g); break;
            case A_PALG:   R[a] = run_PALG(g); break;
            case A_PPTS:   R[a] = run_PPTS(g); break;
            case A_PSLS:   R[a] = run_PSLS(g); break;
            case A_HMDSBL: { HMDSEngine e(g, cfg_hmds_bl(capT)); R[a] = e.run(); break; }
            case A_HMDS:   { HMDSEngine e(g, cfg_hmds(capT));    R[a] = e.run(); break; }
            case A_CPAHS:  { R[a] = run_CPA_HS(g, g_cpaCap > 0 ? g_cpaCap : capT); break; }
        }
        row.rt[a] = chrono::duration<double, micro>(chrono::steady_clock::now() - t0).count();
        row.ms[a] = R[a].makespan;
        row.nodes[a] = R[a].nodes;
        row.ok[a] = verify_schedule(g, R[a]) ? 1 : 0;
        if (row.ms[a] < row.cp * (1 - 1e-9)) row.slr_violation = true;
    }
    if (row.ms[A_HMDS] > row.ms[A_HMDSBL] * (1 + 1e-9)) row.hmds_inv_violation = true;
    if (row.ms[A_CPAHS] > row.ms[A_HMDSBL] * (1 + 1e-9)) row.cpahs_inv_violation = true;
    return row;
}

// ----------------------------------------------------------------------------
// Reporting (Strictly 8 Algorithms)
// ----------------------------------------------------------------------------
static bool is_tie(double a, double b) {
    return fabs(a - b) <= 1e-9 * max(1.0, max(fabs(a), fabs(b)));
}
struct WTL { long long w = 0, t = 0, l = 0; };
static WTL pairwise(const vector<const Row*>& rs, int a, int b) {
    WTL x;
    for (auto* r : rs) {
        if (is_tie(r->ms[a], r->ms[b])) ++x.t;
        else if (r->ms[a] < r->ms[b]) ++x.w;
        else ++x.l;
    }
    return x;
}
static double mean_slr(const vector<const Row*>& rs, int a) {
    double s = 0;
    for (auto* r : rs) s += r->ms[a] / r->cp;
    return rs.empty() ? 0 : s / rs.size();
}
static double mean_rt(const vector<const Row*>& rs, int a) {
    double s = 0;
    for (auto* r : rs) s += r->rt[a];
    return rs.empty() ? 0 : s / rs.size();
}
static string format_sign_test_p(long long w, long long l) {
    long long n = w + l;
    if (n == 0) return "1.00e+00";
    long long m = max(w, l);
    double ln2 = log(2.0);
    auto log_pmf = [&](long long k) {
        return lgamma((double)n + 1.0) - lgamma((double)k + 1.0)
               - lgamma((double)(n - k) + 1.0) - n * ln2;
    };
    double lp_max = log_pmf(m);
    double sum_rel = 0.0;
    for (long long k = m; k <= n; ++k) {
        double d = log_pmf(k) - lp_max;
        if (d < -50.0) break;
        sum_rel += exp(d);
    }
    double log_p = min(0.0, ln2 + lp_max + log(sum_rel));
    char buf[64];
    if (log_p > -700.0) {
        snprintf(buf, sizeof(buf), "%.2e", exp(log_p));
    } else {
        double log10_p = log_p / log(10.0);
        long long exp10 = (long long)floor(log10_p);
        double mant = pow(10.0, log10_p - (double)exp10);
        if (mant >= 9.995) { mant /= 10.0; ++exp10; }
        snprintf(buf, sizeof(buf), "%.2fe%lld", mant, exp10);
    }
    return buf;
}
static string pct(long long x, long long n) {
    char b[32];
    snprintf(b, 32, "%5.1f", n ? 100.0 * x / n : 0.0);
    return b;
}

// Table-2 style pairwise matrix: cell = better% / equal% / worse% of ROW vs COLUMN
static void print_pairwise_matrix(const vector<const Row*>& rs, ostream& os) {
    long long n = rs.size();
    os << "\n--- Pairwise makespan comparison (Better% / Equal% / Worse% of ROW vs COLUMN), n=" << n << " ---\n";
    os << left << setw(10) << "";
    for (int j = 0; j < NALG; ++j) os << setw(19) << ANAME[j];
    os << "\n" << string(10 + 19 * NALG, '-') << "\n";
    for (int i = NALG - 1; i >= 0; --i) {
        os << left << setw(10) << ANAME[i];
        for (int j = 0; j < NALG; ++j) {
            if (i == j) { os << setw(19) << "-"; continue; }
            WTL x = pairwise(rs, i, j);
            char b[64];
            snprintf(b, 64, "%.1f/%.1f/%.1f", n ? 100.0 * x.w / n : 0.0, n ? 100.0 * x.t / n : 0.0,
                     n ? 100.0 * x.l / n : 0.0);
            os << setw(19) << b;
        }
        os << "\n";
    }
}

// CPA_HS vs every one of the 7 paper algorithms
static void print_vs(const vector<const Row*>& rs, const string& label, ostream& os) {
    if (rs.empty()) return;
    long long n = rs.size();
    os << "\n====== CPA_HS vs ALL 7 PAPER ALGORITHMS [" << label << ", n=" << n << "] ======\n";
    os << left << setw(10) << "Baseline" << setw(9) << "Better%" << setw(9) << "Equal%" << setw(9) << "Worse%"
       << setw(12) << "AvgSLR" << setw(13) << "SLR red.(%)" << setw(14) << "AIS Eq.7(%)" << "sign-test p\n";
    os << string(86, '-') << "\n";
    double sc = mean_slr(rs, A_CPAHS);
    for (int a : {A_HEFT, A_PEFT, A_PALG, A_PPTS, A_PSLS, A_HMDSBL, A_HMDS}) {
        WTL x = pairwise(rs, A_CPAHS, a);
        double sa = mean_slr(rs, a);
        string p = format_sign_test_p(x.w, x.l);
        os << left << setw(10) << ANAME[a] << setw(9) << pct(x.w, n) << setw(9) << pct(x.t, n) << setw(9)
           << pct(x.l, n) << fixed << setprecision(4) << setw(12) << sa << setprecision(2) << setw(13)
           << (100.0 * (sa - sc) / sa) << setw(14) << (100.0 * (sa - sc) / sc) << p << "\n";
    }
    os << string(86, '-') << "\n";
    os << "CPA_HS average SLR = " << fixed << setprecision(4) << sc
       << "   (SLR red. = (SLR_base-SLR_cpa)/SLR_base ; AIS Eq.7 of the paper = (SLR_base-SLR_cpa)/SLR_cpa)\n";
}

static void slr_by(const vector<const Row*>& rs, const string& title, const char* kname,
                   const function<double(const Row*)>& key, ostream& os) {
    if (rs.empty()) return;
    map<double, vector<const Row*>> m;
    for (auto* r : rs) m[key(r)].push_back(r);
    os << "\n-- Average SLR vs " << title << " (lower is better) --\n";
    os << left << setw(8) << kname;
    for (int a = 0; a < NALG; ++a) os << setw(10) << ANAME[a];
    os << setw(8) << "n" << "CPA_HS-vs-HMDS gain%\n";
    for (auto& kv : m) {
        os << left << defaultfloat << setw(8) << kv.first << fixed << setprecision(3);
        for (int a = 0; a < NALG; ++a) os << setw(10) << mean_slr(kv.second, a);
        double sh = mean_slr(kv.second, A_HMDS), sc = mean_slr(kv.second, A_CPAHS);
        os << setw(8) << kv.second.size() << setprecision(2) << 100.0 * (sh - sc) / sh << "\n";
    }
}

static void runtime_table(const vector<const Row*>& rs, const string& label, ostream& os) {
    if (rs.empty()) return;
    os << "\n-- Mean run-time, " << label << " (microseconds; single-instance wall time) --\n";
    os << left << setw(10) << "Algo" << setw(14) << "Mean us" << setw(16) << "Slowdown vs Bl" << "Mean nodes\n";
    double base = mean_rt(rs, A_HMDSBL);
    for (int a = 0; a < NALG; ++a) {
        double nn = 0;
        for (auto* r : rs) nn += (double)r->nodes[a];
        os << left << setw(10) << ANAME[a] << fixed << setprecision(1) << setw(14) << mean_rt(rs, a)
           << setprecision(2) << setw(16) << (base > 0 ? mean_rt(rs, a) / base : 0.0) << setprecision(0)
           << nn / rs.size() << "\n";
    }
}

static void print_tables(const vector<Row>& rows, ostream& os) {
    vector<const Row*> by[4];
    for (auto& r : rows) by[r.suite].push_back(&r);
    long long bad[NALG] = {0}, slrv = 0, inv_hmds = 0, inv_cpa = 0;
    for (auto& r : rows) {
        for (int a = 0; a < NALG; ++a)
            if (!r.ok[a]) ++bad[a];
        slrv += r.slr_violation;
        inv_hmds += r.hmds_inv_violation;
        inv_cpa += r.cpahs_inv_violation;
    }
    os << "\n================ SELF-CHECKS (8 ALGORITHMS) ================\n";
    bool allok = true;
    for (int a = 0; a < NALG; ++a) {
        os << left << setw(12) << ANAME[a] << " invalid schedules: " << bad[a] << "\n";
        allok &= (bad[a] == 0);
    }
    os << "SLR < 1 violations: " << slrv << " | HMDS > HMDS_Bl: " << inv_hmds
       << " | CPA_HS > HMDS_Bl: " << inv_cpa << "\n";
    os << (allok && !slrv && !inv_hmds && !inv_cpa ? "ALL CHECKS PASSED\n"
                                                   : "*** CHECKS FAILED -- DO NOT TRUST RESULTS ***\n");

    const char* LABEL[4] = {"RANDOM DAGs", "GAUSSIAN ELIMINATION", "GAUSSIAN ELIMINATION (large)", "EPIGENOMICS"};
    for (int s = 0; s < 4; ++s) {
        const auto& rs = by[s];
        if (rs.empty()) continue;
        os << "\n\n################ SUITE: " << LABEL[s] << " ################\n";
        if (s == S_RANDOM) print_pairwise_matrix(rs, os);   // paper Table 2
        print_vs(rs, LABEL[s], os);
        // Paper Experiment-2 style breakdowns
        slr_by(rs, "number of tasks |V|", "V", [](const Row* r) { return (double)r->V; }, os);
        slr_by(rs, "number of processors |P|", "P", [](const Row* r) { return (double)r->P; }, os);
        slr_by(rs, "CCR", "CCR", [](const Row* r) { return r->ccr; }, os);
        slr_by(rs, "heterogeneity beta", "beta", [](const Row* r) { return r->beta; }, os);
        if (s == S_RANDOM) slr_by(rs, "shape alpha", "alpha", [](const Row* r) { return r->alpha; }, os);
        runtime_table(rs, LABEL[s], os);   // paper Experiment-3/5 style
    }

    os << "\n\n====== SUMMARY: AVERAGE SLR ACROSS SUITES (LOWER IS BETTER) ======\n";
    os << left << setw(12) << "Algorithm";
    for (int s = 0; s < 4; ++s) os << setw(18) << (string(SNAME[s]) + "(" + to_string(by[s].size()) + ")");
    os << "\n" << string(84, '-') << "\n";
    for (int a = 0; a < NALG; ++a) {
        os << left << setw(12) << ANAME[a] << fixed << setprecision(4);
        for (int s = 0; s < 4; ++s) os << setw(18) << (by[s].empty() ? 0.0 : mean_slr(by[s], a));
        os << "\n";
    }
    for (int s = 0; s < 4; ++s) {
        if (by[s].empty()) continue;
        WTL x = pairwise(by[s], A_CPAHS, A_HMDS);
        os << "suite " << SNAME[s] << ": CPA_HS vs HMDS W/T/L = " << x.w << "/" << x.t << "/" << x.l << "\n";
    }
}

// ============================================================================
// Experiments 4, 5, 6 of the HMDS paper (Sec. 5.3), run for HMDS and CPA-HS
//
//   Exp-4 : number of processor choices ops = 1..4           (paper Fig. 5(e),(f))
//   Exp-5 : OEFT degradation bound lambda sweep, AIS and ASD (paper Fig. 6(b))
//   Exp-6 : search-budget capT sweep at lambda = 3,5,10      (paper Table 3)
//   Exp-6b: (extra) TIME-MATCHED comparison: HMDS is given the same wall-clock
//           time that CPA-HS actually used, so a speed advantage cannot hide.
//
// Setup follows the paper: Gaussian Elimination (or Epigenomics), |P|=4, CCR=0.5,
// beta=0.75, nu=6..10 (|V|=20..54), 100 task graphs per data point.
//
// Conventions
//   SLR  = makespan / sum of min-execution-times on the critical path (Eq. 6)
//   AIS  = (SLR_Bl - SLR_X) / SLR_X * 100               (Eq. 7, on mean SLRs)
//   ASD  = mean run-time of X / mean run-time of HMDS_Bl
//   CPA-HS "ops" = base processor choices; tasks on the CPA-HS critical path get ops+1
//          (default ops=2 -> 3, identical to the original CPA-HS), lambda likewise x1.5.
// ============================================================================
enum { X_BL = 0, X_HMDS = 1, X_CPA = 2, X_HMDS_TM = 3 };
static const char* XNAME[4] = {"HMDS_Bl", "HMDS", "CPA_HS", "HMDS_tm"};

struct ExpRec {
    int exp = 0, algo = 0, V = 0, rep = 0, ops = 0;
    double lam = 0;
    long long capT = 0;
    double slr = 0, ms = 0, rt_us = 0;
    long long nodes = 0;
    char ok = 1, exhausted = 0;
};

static const long long CAP_INF = 1LL << 40;

static ExpRec exp_run(const DAG& g, double cpmin, int exp, int algo, int rep, int ops, double lam,
                      long long capT, double deadline_us = -1.0) {
    ExpRec x;
    x.exp = exp; x.algo = algo; x.V = g.V; x.rep = rep; x.ops = ops; x.lam = lam; x.capT = capT;
    ScheduleResult R;
    if (algo == X_BL) {
        const int K = 32;
        auto t0 = chrono::steady_clock::now();
        for (int k = 0; k < K; ++k) {
            HMDSEngine e(g, {1, lam, 0.1, capT});
            R = e.run();
            x.exhausted = !e.stop;
        }
        x.rt_us = chrono::duration<double, micro>(chrono::steady_clock::now() - t0).count() / K;
    } else {
        auto t0 = chrono::steady_clock::now();
        if (algo == X_CPA) {
            R = run_CPA_HS(g, capT, ops, lam);
            x.exhausted = R.nodes < capT * (long long)g.V;
        } else {
            Cfg c{ops, lam, 0.1, capT};
            HMDSEngine e(g, c);
            e.deadline_us = deadline_us;
            R = e.run();
            x.exhausted = !e.stop;
        }
        x.rt_us = chrono::duration<double, micro>(chrono::steady_clock::now() - t0).count();
    }
    x.ms = R.makespan;
    x.slr = R.makespan / cpmin;
    x.nodes = R.nodes;
    x.ok = verify_schedule(g, R) ? 1 : 0;
    return x;
}

static DAG exp_graph(const string& kind, int shape, int P, double ccr, double beta, uint64_t sd,
                     const Lists& Ls) {
    Rng r(sd);
    CostParams cp;
    cp.startup = 0.0;
    cp.wdag = r.pick(Ls.wdag);
    cp.sigma = r.pick(Ls.sigma);
    cp.B = r.pick(Ls.B);
    cp.beta = beta;
    cp.ccr = ccr;
    return kind == "epi" ? gen_epi(shape, P, cp, r) : gen_gauss(shape, P, cp, r);
}

struct ExpCfg {
    string which = "all";       // 4 | 5 | 6 | all
    string kind = "ge";         // ge | epi
    int reps = 100;             // graphs per data point (paper: 100)
    int P = 4;
    double ccr = 0.5, beta = 0.75;
    long long capT5 = 1024;     // Exp-5 budget (paper's global capT = 2^10)
    long long capT4 = 4096;     // Exp-4 budget; paper ran Exp-4 uncapped (hours) -> capped here
    string csv = "experiments.csv", report = "experiments_report.txt";
};

static string cap_label(long long c) {
    int k = 0;
    while ((1LL << k) < c) ++k;
    return "2^" + to_string(k);
}

static void run_experiments(const ExpCfg& X, uint64_t seed, const Lists& Ls) {
    const bool d4 = (X.which == "4" || X.which == "all");
    const bool d5 = (X.which == "5" || X.which == "all");
    const bool d6 = (X.which == "6" || X.which == "all");
    const vector<int> OPS = {1, 2, 3, 4};
    const vector<double> LAMS5 = {1, 3, 5, 10, 15, 20, 100};
    const vector<double> LAMS6 = {3, 5, 10};
    const vector<long long> CAPS6 = {2, 4, 16, 64, 256, 1024, 4096};

    vector<double> shapesD = (X.kind == "epi") ? Ls.theta : Ls.nu;
    vector<int> shapes;
    for (double s : shapesD) shapes.push_back((int)s);
    const long long nItems = (long long)shapes.size() * X.reps;
    vector<vector<ExpRec>> per(nItems);

    auto t0 = chrono::steady_clock::now();
    atomic<long long> done(0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1)
#endif
    for (long long it = 0; it < nItems; ++it) {
        int si = (int)(it / X.reps), rep = (int)(it % X.reps);
        uint64_t sd = splitmix64(seed ^ splitmix64(0xE4E5E6ULL + (uint64_t)it));
        DAG g = exp_graph(X.kind, shapes[si], X.P, X.ccr, X.beta, sd, Ls);
        double cpmin = compute_cp_min(g);
        vector<ExpRec>& out = per[it];

        // reference: greedy HMDS_Bl (one record per experiment)
        if (d4) out.push_back(exp_run(g, cpmin, 4, X_BL, rep, 1, 100.0, 0));
        if (d5) out.push_back(exp_run(g, cpmin, 5, X_BL, rep, 1, 5.0, 0));
        if (d6) out.push_back(exp_run(g, cpmin, 6, X_BL, rep, 1, 5.0, 0));

        if (d4)
            for (int ops : OPS)
                for (int a : {X_HMDS, X_CPA})
                    out.push_back(exp_run(g, cpmin, 4, a, rep, ops, 100.0, X.capT4));
        if (d5)
            for (double lam : LAMS5)
                for (int a : {X_HMDS, X_CPA})
                    out.push_back(exp_run(g, cpmin, 5, a, rep, 2, lam, X.capT5));
        if (d6) {
            for (double lam : LAMS6)
                for (long long cap : CAPS6)
                    for (int a : {X_HMDS, X_CPA})
                        out.push_back(exp_run(g, cpmin, 6, a, rep, 2, lam, cap));
            // Exp-6b time-matched (lambda = 5): HMDS may run as long as CPA-HS actually did
            for (long long cap : CAPS6) {
                ExpRec c = exp_run(g, cpmin, 66, X_CPA, rep, 2, 5.0, cap);
                out.push_back(c);
                out.push_back(exp_run(g, cpmin, 66, X_HMDS_TM, rep, 2, 5.0, CAP_INF, c.rt_us));
                out.back().capT = cap;  // keyed by the CPA-HS budget that set the deadline
            }
        }
        long long dn = ++done;
        if (dn % max(1LL, nItems / 10) == 0) {
#ifdef _OPENMP
#pragma omp critical
#endif
            cout << "  experiments: " << dn << " / " << nItems << " graphs ("
                 << fixed << setprecision(1)
                 << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << " s)" << endl;
        }
    }

    vector<ExpRec> recs;
    for (auto& v : per) recs.insert(recs.end(), v.begin(), v.end());

    // ---- sanity: every schedule must be valid -------------------------------------------
    long long bad = 0;
    for (auto& r : recs) bad += !r.ok;

    // ---- CSV ---------------------------------------------------------------------------
    {
        ofstream f(X.csv);
        f << "exp,algo,V,rep,ops,lambda,capT,slr,makespan,rt_us,nodes,exhausted,valid\n" << setprecision(10);
        for (auto& r : recs)
            f << r.exp << "," << XNAME[r.algo] << "," << r.V << "," << r.rep << "," << r.ops << ","
              << r.lam << "," << r.capT << "," << r.slr << "," << r.ms << "," << r.rt_us << ","
              << r.nodes << "," << (int)r.exhausted << "," << (int)r.ok << "\n";
    }

    // ---- helpers -----------------------------------------------------------------------
    set<int> Vset;
    for (auto& r : recs) Vset.insert(r.V);
    vector<int> Vs(Vset.begin(), Vset.end());
    int Vmax = Vs.empty() ? 0 : Vs.back();

    auto sel = [&](int exp, int algo, int ops, double lam, long long capT, int V) {
        vector<const ExpRec*> v;
        for (auto& r : recs)
            if (r.exp == exp && r.algo == algo && r.ops == ops && r.lam == lam && r.capT == capT &&
                (V < 0 || r.V == V))
                v.push_back(&r);
        return v;
    };
    auto mslr = [](const vector<const ExpRec*>& v) {
        double s = 0; for (auto* r : v) s += r->slr; return v.empty() ? 0.0 : s / v.size();
    };
    auto mrt = [](const vector<const ExpRec*>& v) {
        double s = 0; for (auto* r : v) s += r->rt_us; return v.empty() ? 0.0 : s / v.size();
    };
    auto pexh = [](const vector<const ExpRec*>& v) {
        double s = 0; for (auto* r : v) s += r->exhausted; return v.empty() ? 0.0 : 100.0 * s / v.size();
    };
    auto ais = [](double slrBl, double slrX) { return slrX > 0 ? (slrBl - slrX) / slrX * 100.0 : 0.0; };
    auto wtl = [](const vector<const ExpRec*>& a, const vector<const ExpRec*>& b) {
        WTL x;
        size_t n = min(a.size(), b.size());
        for (size_t i = 0; i < n; ++i) {
            if (is_tie(a[i]->ms, b[i]->ms)) ++x.t;
            else if (a[i]->ms < b[i]->ms) ++x.w;
            else ++x.l;
        }
        return x;
    };
    auto fmt = [](double v, int p = 2) { ostringstream o; o << fixed << setprecision(p) << v; return o.str(); };

    ostringstream os;
    os << "################ EXPERIMENTS 4-6 (HMDS paper Sec. 5.3) : HMDS vs CPA-HS ################\n";
    os << "graph=" << (X.kind == "epi" ? "Epigenomics" : "Gaussian Elimination") << "  |P|=" << X.P
       << "  CCR=" << X.ccr << "  beta=" << X.beta << "  graphs per data point=" << X.reps
       << "  seed=" << seed << "\n";
    os << "sizes |V| = ";
    for (int v : Vs) os << v << " ";
    os << "\nSLR: lower is better.  AIS = (SLR_Bl-SLR_X)/SLR_X*100 (higher is better).  "
          "ASD = run-time / HMDS_Bl run-time.\n";
    os << "Self-check: invalid schedules = " << bad << (bad ? "   <-- PROBLEM\n" : "   OK\n");

    // =====================================================================================
    if (d4) {
        os << "\n\n=============== EXPERIMENT 4: processor choices (ops) sweep ===============\n";
        os << "lambda=100 (no OEFT bound), search budget capT=" << cap_label(X.capT4)
           << " x |V| node expansions\n(the paper ran this uncapped for hours at |V|=54; ops=3,4 are "
              "therefore budget-limited here)\n";
        os << "\n-- 4a: average SLR --\n" << left << setw(6) << "|V|" << setw(10) << "HMDS_Bl";
        for (int o : OPS) os << setw(9) << ("HMDS o=" + to_string(o));
        for (int o : OPS) os << setw(10) << ("CPA o=" + to_string(o));
        os << "\n";
        for (int V : Vs) {
            os << left << setw(6) << V << setw(10) << fmt(mslr(sel(4, X_BL, 1, 100.0, 0, V)), 3);
            for (int o : OPS) os << setw(9) << fmt(mslr(sel(4, X_HMDS, o, 100.0, X.capT4, V)), 3);
            for (int o : OPS) os << setw(10) << fmt(mslr(sel(4, X_CPA, o, 100.0, X.capT4, V)), 3);
            os << "\n";
        }
        os << "\n-- 4b: marginal SLR reduction (%) when ops is increased (paper: ~7.4% for 1->2, "
              "0.19% for 2->3, 0 for 3->4 at |V|=54) --\n";
        os << left << setw(6) << "|V|";
        for (const char* a : {"HMDS", "CPA"})
            for (const char* t : {"1->2", "2->3", "3->4"}) os << setw(11) << (string(a) + " " + t);
        os << "\n";
        for (int V : Vs) {
            os << left << setw(6) << V;
            for (int a : {X_HMDS, X_CPA})
                for (int o = 1; o <= 3; ++o) {
                    double s0 = mslr(sel(4, a, o, 100.0, X.capT4, V)), s1 = mslr(sel(4, a, o + 1, 100.0, X.capT4, V));
                    os << setw(11) << fmt(s0 > 0 ? (s0 - s1) / s0 * 100.0 : 0.0, 2);
                }
            os << "\n";
        }
        os << "\n-- 4c: mean run-time (ms) --\n" << left << setw(6) << "|V|" << setw(10) << "HMDS_Bl";
        for (int o : OPS) os << setw(9) << ("HMDS o=" + to_string(o));
        for (int o : OPS) os << setw(10) << ("CPA o=" + to_string(o));
        os << "\n";
        for (int V : Vs) {
            os << left << setw(6) << V << setw(10) << fmt(mrt(sel(4, X_BL, 1, 100.0, 0, V)) / 1000.0, 4);
            for (int o : OPS) os << setw(9) << fmt(mrt(sel(4, X_HMDS, o, 100.0, X.capT4, V)) / 1000.0, 2);
            for (int o : OPS) os << setw(10) << fmt(mrt(sel(4, X_CPA, o, 100.0, X.capT4, V)) / 1000.0, 2);
            os << "\n";
        }
        os << "\n-- 4d: % of runs whose search finished BEFORE hitting the budget --\n";
        os << left << setw(6) << "|V|";
        for (int o : OPS) os << setw(9) << ("HMDS o=" + to_string(o));
        for (int o : OPS) os << setw(10) << ("CPA o=" + to_string(o));
        os << "\n";
        for (int V : Vs) {
            os << left << setw(6) << V;
            for (int o : OPS) os << setw(9) << fmt(pexh(sel(4, X_HMDS, o, 100.0, X.capT4, V)), 1);
            for (int o : OPS) os << setw(10) << fmt(pexh(sel(4, X_CPA, o, 100.0, X.capT4, V)), 1);
            os << "\n";
        }
        os << "\n-- 4e: CPA_HS vs HMDS at equal ops (pooled over all sizes): W/T/L % --\n";
        for (int o : OPS) {
            WTL x = wtl(sel(4, X_CPA, o, 100.0, X.capT4, -1), sel(4, X_HMDS, o, 100.0, X.capT4, -1));
            long long n = x.w + x.t + x.l;
            os << "ops=" << o << "  " << pct(x.w, n) << " / " << pct(x.t, n) << " / " << pct(x.l, n)
               << "   sign-test p=" << format_sign_test_p(x.w, x.l) << "\n";
        }
    }

    // =====================================================================================
    if (d5) {
        os << "\n\n=============== EXPERIMENT 5: lambda sweep (ops=2, capT=" << cap_label(X.capT5)
           << ") ===============\n";
        auto table = [&](const char* title, bool wantAIS) {
            for (int a : {X_HMDS, X_CPA}) {
                os << "\n-- " << title << " : " << XNAME[a] << " --\n" << left << setw(8) << "|V|";
                for (double l : LAMS5) os << setw(9) << ("l=" + fmt(l, 0) + "%");
                os << "\n";
                vector<int> rowsV = Vs;
                rowsV.push_back(-1);
                for (int V : rowsV) {
                    os << left << setw(8) << (V < 0 ? string("ALL") : to_string(V));
                    double slrBl = mslr(sel(5, X_BL, 1, 5.0, 0, V)), rtBl = mrt(sel(5, X_BL, 1, 5.0, 0, V));
                    for (double l : LAMS5) {
                        auto v = sel(5, a, 2, l, X.capT5, V);
                        os << setw(9) << (wantAIS ? fmt(ais(slrBl, mslr(v)), 2) : fmt(mrt(v) / max(rtBl, 1e-9), 1));
                    }
                    os << "\n";
                }
            }
        };
        table("5a: Average Improvement in SLR vs HMDS_Bl, AIS (%)", true);
        table("5b: Average slowdown vs HMDS_Bl, ASD (x)", false);
        os << "\n-- 5c: share of the maximum gain (lambda=100) already captured at lambda=5 "
              "(paper: 93% for HMDS at |V|=54) --\n";
        for (int a : {X_HMDS, X_CPA})
            for (int V : {Vmax, -1}) {
                double b = mslr(sel(5, X_BL, 1, 5.0, 0, V));
                double g5 = b - mslr(sel(5, a, 2, 5.0, X.capT5, V)), g100 = b - mslr(sel(5, a, 2, 100.0, X.capT5, V));
                os << left << setw(9) << XNAME[a] << setw(12) << (V < 0 ? string("all sizes") : "|V|=" + to_string(V))
                   << fmt(g100 > 0 ? 100.0 * g5 / g100 : 0.0, 1) << " %\n";
            }
        os << "\n-- 5d: CPA_HS vs HMDS at equal lambda (pooled): W/T/L % --\n";
        for (double l : LAMS5) {
            WTL x = wtl(sel(5, X_CPA, 2, l, X.capT5, -1), sel(5, X_HMDS, 2, l, X.capT5, -1));
            long long n = x.w + x.t + x.l;
            os << "lambda=" << setw(4) << fmt(l, 0) << pct(x.w, n) << " / " << pct(x.t, n) << " / " << pct(x.l, n)
               << "   p=" << format_sign_test_p(x.w, x.l) << "\n";
        }
    }

    // =====================================================================================
    if (d6) {
        os << "\n\n=============== EXPERIMENT 6: search-budget (capT) sweep, ops=2 ===============\n";
        os << "AIS(%) vs HMDS_Bl (paper Table 3 form).  Budget = capT x |V| node expansions.\n";
        for (int V : {Vmax, -1}) {
            os << "\n-- 6a: AIS (%)   [" << (V < 0 ? string("all sizes pooled") : "|V|=" + to_string(V)) << "] --\n";
            double slrBl = mslr(sel(6, X_BL, 1, 5.0, 0, V));
            os << left << setw(9) << "lambda" << setw(9) << "algo";
            for (long long c : CAPS6) os << setw(8) << cap_label(c);
            os << "\n";
            for (double l : LAMS6)
                for (int a : {X_HMDS, X_CPA}) {
                    os << left << setw(9) << (fmt(l, 0) + "%") << setw(9) << XNAME[a];
                    for (long long c : CAPS6) os << setw(8) << fmt(ais(slrBl, mslr(sel(6, a, 2, l, c, V))), 2);
                    os << "\n";
                }
        }
        os << "\n-- 6b: mean run-time (ms), |V|=" << Vmax << " --\n";
        os << left << setw(9) << "lambda" << setw(9) << "algo";
        for (long long c : CAPS6) os << setw(9) << cap_label(c);
        os << "\n";
        for (double l : LAMS6)
            for (int a : {X_HMDS, X_CPA}) {
                os << left << setw(9) << (fmt(l, 0) + "%") << setw(9) << XNAME[a];
                for (long long c : CAPS6) os << setw(9) << fmt(mrt(sel(6, a, 2, l, c, Vmax)) / 1000.0, 2);
                os << "\n";
            }
        os << "\n-- 6c: % of runs that FINISHED the search before the budget, |V|=" << Vmax << " --\n";
        os << left << setw(9) << "lambda" << setw(9) << "algo";
        for (long long c : CAPS6) os << setw(8) << cap_label(c);
        os << "\n";
        for (double l : LAMS6)
            for (int a : {X_HMDS, X_CPA}) {
                os << left << setw(9) << (fmt(l, 0) + "%") << setw(9) << XNAME[a];
                for (long long c : CAPS6) os << setw(8) << fmt(pexh(sel(6, a, 2, l, c, Vmax)), 1);
                os << "\n";
            }
        os << "\n-- 6d: CPA_HS vs HMDS at the SAME node budget, lambda=5% (pooled): W/T/L % --\n";
        for (long long c : CAPS6) {
            WTL x = wtl(sel(6, X_CPA, 2, 5.0, c, -1), sel(6, X_HMDS, 2, 5.0, c, -1));
            long long n = x.w + x.t + x.l;
            os << "capT=" << setw(6) << cap_label(c) << pct(x.w, n) << " / " << pct(x.t, n) << " / " << pct(x.l, n)
               << "   p=" << format_sign_test_p(x.w, x.l) << "\n";
        }
        os << "\n-- 6e: TIME-MATCHED: HMDS (uncapped nodes) gets the wall-clock time CPA_HS used; lambda=5% --\n";
        os << "mean SLR (all sizes) and W/T/L of CPA_HS vs time-matched HMDS\n";
        os << left << setw(8) << "capT" << setw(11) << "CPA SLR" << setw(11) << "HMDS_tm" << setw(12) << "CPA ms"
           << setw(12) << "HMDS_tm ms" << setw(12) << "HMDS done%" << setw(11) << "CPA>Bl%" << "W/T/L %  (p)\n";
        auto bl6 = sel(6, X_BL, 1, 5.0, 0, -1);
        for (long long c : CAPS6) {
            auto a = sel(66, X_CPA, 2, 5.0, c, -1), b = sel(66, X_HMDS_TM, 2, 5.0, c, -1);
            WTL x = wtl(a, b);
            WTL xbl = wtl(a, bl6);
            long long n = x.w + x.t + x.l;
            os << left << setw(8) << cap_label(c) << setw(11) << fmt(mslr(a), 4) << setw(11) << fmt(mslr(b), 4)
               << setw(12) << fmt(mrt(a) / 1000.0, 3) << setw(12) << fmt(mrt(b) / 1000.0, 3) << setw(12)
               << fmt(pexh(b), 1) << setw(11) << pct(xbl.l, n) << pct(x.w, n) << "/" << pct(x.t, n) << "/" << pct(x.l, n) << "  ("
               << format_sign_test_p(x.w, x.l) << ")\n";
        }
        os << "('HMDS done%' = share of runs where HMDS exhausted its own pruned tree before the deadline. "
              "If high, extra time cannot help HMDS and CPA-HS's gain is structural, not a time advantage.)\n";
        os << "NOTE: 6e (and all run-time columns) depend on wall-clock time. Use --threads 1 and an idle machine; "
              "6e is not bit-reproducible between runs, while SLR/W-T-L tables in 4, 5, 6a-6d are.\n";
    }

    string txt = os.str();
    cout << txt;
    ofstream rep(X.report);
    if (rep) { rep << txt; cout << "\nReport written to " << X.report << ", raw data to " << X.csv << "\n"; }
}

// ----------------------------------------------------------------------------
// CLI
// ----------------------------------------------------------------------------
static vector<double> parse_list(const string& s) {
    vector<double> v;
    stringstream ss(s);
    string t;
    while (getline(ss, t, ','))
        if (!t.empty()) v.push_back(atof(t.c_str()));
    return v;
}

static void usage() {
    cout << "hmds_bench_final [options]\n"
            "  --suite all|random|ge|gelarge|epi   (default all)\n"
            "  --n-random N       number of random DAGs (default 150000)\n"
            "  --reps R           replicates per (shape,P,CCR,beta) cell for ge/epi (default 2)\n"
            "  --capT K           search budget = K*|V| node expansions (default 1024)\n"
            "  --seed S           base seed (default 2021106)\n"
            "  --threads T        OpenMP threads (default: all; use 1 for clean runtimes)\n"
            "  --out FILE         per-instance CSV (default results.csv)\n"
            "  --report FILE      full analysis report (default analysis_report.txt)\n"
            "  --p-adj X          random-DAG extra-edge prob. between adjacent levels (default 0.25)\n"
            "  --p-skip X         random-DAG edge prob. skipping one level (default 0.08)\n"
            "  --quick            3000 random DAGs, reps=1\n"
            "  --cpa-capT K       give CPA-HS its own budget (default: same as --capT); e.g. 256 vs HMDS 1024\n"
            "\nPaper experiments 4-6 (HMDS vs CPA-HS), replaces the normal benchmark run:\n"
            "  --exp 4|5|6|all    run those experiments (Fig.5e,f / Fig.6b / Table 3 of the HMDS paper)\n"
            "  --exp-reps N       task graphs per data point (default 100, as in the paper)\n"
            "  --exp-graph ge|epi benchmark DAG family (default ge)\n"
            "  --exp-P N / --exp-ccr X / --exp-beta X   fixed params (defaults 4 / 0.5 / 0.75)\n"
            "  --exp4-capT K      Exp-4 node budget multiplier (default 4096)\n"
            "  --exp5-capT K      Exp-5 node budget multiplier (default 1024)\n"
            "  --exp-csv FILE     raw records (default experiments.csv)\n"
            "  --exp-report FILE  tables (default experiments_report.txt)\n";
}

int main(int argc, char** argv) {
    string suite = "all", outFile = "results.csv", reportFile = "analysis_report.txt";
    long long nRandom = 150000, capT = 1024;
    int reps = 2, threads = 0;
    uint64_t seed = 2021106;
    Lists Ls;
    ExpCfg XC;
    bool runExp = false;

    for (int i = 1; i < argc; ++i) {
        string a = argv[i];
        auto nxt = [&]() -> string {
            if (i + 1 >= argc) { usage(); exit(1); }
            return argv[++i];
        };
        if (a == "--help" || a == "-h") { usage(); return 0; }
        else if (a == "--quick") { nRandom = 3000; reps = 1; }
        else if (a == "--suite") suite = nxt();
        else if (a == "--n-random") nRandom = atoll(nxt().c_str());
        else if (a == "--reps") reps = atoi(nxt().c_str());
        else if (a == "--capT") capT = atoll(nxt().c_str());
        else if (a == "--seed") seed = strtoull(nxt().c_str(), nullptr, 10);
        else if (a == "--threads") threads = atoi(nxt().c_str());
        else if (a == "--out") outFile = nxt();
        else if (a == "--report") reportFile = nxt();
        else if (a == "--cpa-capT") g_cpaCap = atoll(nxt().c_str());
        else if (a == "--exp") { XC.which = nxt(); runExp = true; }
        else if (a == "--exp-reps") XC.reps = atoi(nxt().c_str());
        else if (a == "--exp-graph") XC.kind = nxt();
        else if (a == "--exp-P") XC.P = atoi(nxt().c_str());
        else if (a == "--exp-ccr") XC.ccr = atof(nxt().c_str());
        else if (a == "--exp-beta") XC.beta = atof(nxt().c_str());
        else if (a == "--exp4-capT") XC.capT4 = atoll(nxt().c_str());
        else if (a == "--exp5-capT") XC.capT5 = atoll(nxt().c_str());
        else if (a == "--exp-csv") XC.csv = nxt();
        else if (a == "--exp-report") XC.report = nxt();
        else if (a == "--p-adj") P_ADJ = atof(nxt().c_str());
        else if (a == "--p-skip") P_SKIP = atof(nxt().c_str());
        else if (a == "--V") Ls.V = parse_list(nxt());
        else if (a == "--alpha") Ls.alpha = parse_list(nxt());
        else if (a == "--P") Ls.P = parse_list(nxt());
        else if (a == "--wdag") Ls.wdag = parse_list(nxt());
        else if (a == "--sigma") Ls.sigma = parse_list(nxt());
        else if (a == "--beta") Ls.beta = parse_list(nxt());
        else if (a == "--ccr") Ls.ccr = parse_list(nxt());
        else if (a == "--B") Ls.B = parse_list(nxt());
        else if (a == "--nu") Ls.nu = parse_list(nxt());
        else if (a == "--theta") Ls.theta = parse_list(nxt());
        else { cerr << "unknown option " << a << "\n"; usage(); return 1; }
    }
    for (double p : Ls.P)
        if (p > MAXP) { cerr << "P > " << MAXP << " not supported\n"; return 1; }
    for (double v : Ls.V)
        if (v < 3) { cerr << "V must be >= 3\n"; return 1; }
#ifdef _OPENMP
    if (threads > 0) omp_set_num_threads(threads);
#endif

    if (runExp) {
        if (XC.which != "4" && XC.which != "5" && XC.which != "6" && XC.which != "all") {
            cerr << "--exp must be 4, 5, 6 or all\n"; return 1;
        }
        if (XC.kind != "ge" && XC.kind != "epi") { cerr << "--exp-graph must be ge or epi\n"; return 1; }
        if (XC.P > MAXP || XC.P < 2) { cerr << "--exp-P out of range\n"; return 1; }
        run_experiments(XC, seed, Ls);
        return 0;
    }

    vector<Spec> specs;
    auto base = [&](int s, int id) {
        return splitmix64(seed ^ splitmix64((uint64_t)(s + 1) * 0x1000003ULL + (uint64_t)id));
    };
    int id = 0;
    if (suite == "all" || suite == "random")
        for (long long i = 0; i < nRandom; ++i)
            specs.push_back({S_RANDOM, (int)i, base(S_RANDOM, (int)i), 0, 0, 0, 0});
    if (suite == "all" || suite == "ge") {
        id = 0;
        for (double nu : Ls.nu)
            for (double P : Ls.P)
                for (double ccr : Ls.ccr)
                    for (double beta : Ls.beta)
                        for (int k = 0; k < reps; ++k, ++id)
                            specs.push_back({S_GE, id, base(S_GE, id), (int)nu, (int)P, ccr, beta});
    }
    if (suite == "all" || suite == "gelarge") {
        id = 0;
        for (int nu : {10, 12, 14, 16, 18, 20})
            for (int P : {4, 8})
                for (int k = 0; k < max(reps, 3) * 3; ++k, ++id)
                    specs.push_back({S_GELARGE, id, base(S_GELARGE, id), nu, P, 0.5, 0.75});
    }
    if (suite == "all" || suite == "epi") {
        id = 0;
        for (double th : Ls.theta)
            for (double P : Ls.P)
                for (double ccr : Ls.ccr)
                    for (double beta : Ls.beta)
                        for (int k = 0; k < reps; ++k, ++id)
                            specs.push_back({S_EPI, id, base(S_EPI, id), (int)th, (int)P, ccr, beta});
    }
    if (specs.empty()) { usage(); return 1; }
    cout << "hmds_bench_final: " << specs.size() << " DAG instances, 8 algorithms, capT=" << capT
         << " (budget " << capT << "*|V| node expansions), seed=" << seed << endl;

    vector<Row> rows(specs.size());
    atomic<long long> done(0);
    long long step = max(1LL, min(5000LL, (long long)specs.size() / 10));
    auto t0 = chrono::steady_clock::now();
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8)
#endif
    for (long long i = 0; i < (long long)specs.size(); ++i) {
        rows[i] = run_instance(specs[i], Ls, capT);
        long long d = ++done;
        if (d % step == 0) {
#ifdef _OPENMP
#pragma omp critical
#endif
            cout << "  " << d << " / " << specs.size() << " done (" << fixed << setprecision(1)
                 << chrono::duration<double>(chrono::steady_clock::now() - t0).count() << " s)" << endl;
        }
    }

    ofstream out(outFile);
    if (!out) { cerr << "cannot open output file " << outFile << "\n"; return 3; }
    out << "suite,type,id,seed,V,E,P,alpha,beta,ccr,B,wdag,sigma,shape,cp,seq";
    for (int a = 0; a < NALG; ++a)
        out << ",ms_" << ANAME[a] << ",rt_" << ANAME[a] << ",nodes_" << ANAME[a] << ",ok_" << ANAME[a];
    out << "\n" << setprecision(10);
    for (auto& r : rows) {
        out << SNAME[r.suite] << "," << r.type << "," << r.id << "," << r.seed << ","
            << r.V << "," << r.E << "," << r.P << "," << r.alpha << "," << r.beta << ","
            << r.ccr << "," << r.B << "," << r.wdag << "," << r.sigma << "," << r.shape << ","
            << r.cp << "," << r.seq;
        for (int a = 0; a < NALG; ++a)
            out << "," << r.ms[a] << "," << r.rt[a] << "," << r.nodes[a] << "," << (int)r.ok[a];
        out << "\n";
    }
    out.close();
    cout << "\nWrote " << outFile << " (" << rows.size() << " rows)\n";
    print_tables(rows, cout);
    {
        ofstream rep(reportFile);
        if (rep) { print_tables(rows, rep); cout << "Full analysis report written to " << reportFile << "\n"; }
    }
    return 0;
}






