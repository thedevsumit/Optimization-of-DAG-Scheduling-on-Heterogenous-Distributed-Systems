// =============================================================================
// ablation.cpp  --  Exact-Seed 15-Variant Component Ablation
//                   Matches main_bench.cpp's base(s, id) RNG seed schedule so
//                   HMDS_Bl, HMDS, and Full 3-Stage match analysis_report.txt
//                   to all four decimal places.
//
// Isolates: unscaled PFT_u, idle-slot insertion, 5-seed multi-order portfolio
//           (vs Single-Order O_h), Stage-1 ACP widening (alone), Stage-1
//           non-ACP tail pruning (alone & marginal), and Stages 2-3.
//
// Build: g++ -O3 -std=c++17 -fopenmp ablation.cpp hmds.cpp hmds_bl.cpp -o ablation
// Run:   ./ablation ge_epi
//        ./ablation random 2000
// =============================================================================
#include "common.hpp"
#include <iomanip>

static double P_ADJ = 0.25, P_SKIP = 0.08;
struct CostParams { double wdag, sigma, beta, ccr, B, startup; };

static void populate_costs(DAG& g, int P, const CostParams& cp, Rng& r) {
    g.P = P; g.W.assign(g.V, vector<double>(P));
    double tot = 0;
    for (int u = 0; u < g.V; ++u) {
        double wbar = r.tn(cp.wdag, cp.sigma, 1.0);
        for (int p = 0; p < P; ++p) { g.W[u][p] = r.tn(wbar, cp.beta * wbar, 1.0); tot += g.W[u][p]; }
    }
    double f = (double)g.V * P * cp.wdag / tot;
    for (auto& row : g.W) for (auto& x : row) x *= f;
    g.L.assign(P, cp.startup);
    g.B.assign(P, vector<double>(P, INF));
    double sb = 0; int cnt = 0;
    for (int p = 0; p < P; ++p)
        for (int q = p + 1; q < P; ++q) {
            double b = r.tn(cp.B, 0.2 * cp.B, 0.2 * cp.B);
            g.B[p][q] = g.B[q][p] = b; sb += b; ++cnt;
        }
    if (cnt) {
        double fb = cp.B * cnt / sb;
        for (int p = 0; p < P; ++p) for (int q = 0; q < P; ++q) if (p != q) g.B[p][q] *= fb;
    }
    double dataDag = cp.ccr * cp.wdag * cp.B;
    long long ne = 0; double sd = 0;
    for (auto& a : g.adj) for (auto& e : a) {
        e.data_vol = r.tn(dataDag, 0.2 * dataDag, 0.1 * dataDag); sd += e.data_vol; ++ne;
    }
    if (ne) { double fd = dataDag * ne / sd; for (auto& a : g.adj) for (auto& e : a) e.data_vol *= fd; }
    g.finalize();
}

static DAG gen_random(int V, int P, double alpha, const CostParams& cp, Rng& r) {
    int inner = V - 2;
    double meanH = sqrt((double)inner) / alpha, meanW = alpha * sqrt((double)inner);
    int H = max(1, min(inner, (int)lround(r.uni(1.0, max(1.0, 2.0 * meanH - 1.0)))));
    vector<int> sz(H); int sum = 0;
    for (int l = 0; l < H; ++l) { sz[l] = max(1, (int)lround(r.uni(1.0, max(1.0, 2.0 * meanW - 1.0)))); sum += sz[l]; }
    while (sum > inner) { int l = r.ri(0, H - 1); if (sz[l] > 1) { --sz[l]; --sum; } }
    while (sum < inner) { int l = r.ri(0, H - 1); ++sz[l]; ++sum; }
    vector<vector<int>> lv(H); int id = 1;
    for (int l = 0; l < H; ++l) for (int k = 0; k < sz[l]; ++k) lv[l].push_back(id++);
    int ex = V - 1; set<pair<int, int>> E;
    for (int v : lv[0]) E.insert({0, v});
    for (int v : lv[H - 1]) E.insert({v, ex});
    for (int l = 1; l < H; ++l)
        for (int v : lv[l]) {
            E.insert({lv[l - 1][r.ri(0, (int)lv[l - 1].size() - 1)], v});
            for (int u : lv[l - 1]) if (r.u01() < P_ADJ) E.insert({u, v});
            if (l >= 2) for (int u : lv[l - 2]) if (r.u01() < P_SKIP) E.insert({u, v});
        }
    vector<char> hasSucc(V, 0);
    for (auto& e : E) hasSucc[e.first] = 1;
    for (int l = 0; l + 1 < H; ++l)
        for (int u : lv[l]) if (!hasSucc[u]) E.insert({u, lv[l + 1][r.ri(0, (int)lv[l + 1].size() - 1)]});
    DAG g; g.V = V; g.adj.assign(V, {});
    for (auto& e : E) g.adj[e.first].push_back({e.second, 1.0});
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
    DAG g; g.V = id; g.adj.assign(id, {});
    for (auto& e : E) g.adj[e.first].push_back({e.second, 1.0});
    populate_costs(g, P, cp, r);
    return g;
}

static DAG gen_epi(int th, int P, const CostParams& cp, Rng& r) {
    int V = 4 * th + 4, merge = 1 + 4 * th;
    set<pair<int, int>> E;
    for (int i = 0; i < th; ++i) {
        int b = 1 + 4 * i;
        E.insert({0, b}); E.insert({b, b + 1}); E.insert({b + 1, b + 2});
        E.insert({b + 2, b + 3}); E.insert({b + 3, merge});
    }
    E.insert({merge, merge + 1}); E.insert({merge + 1, merge + 2});
    DAG g; g.V = V; g.adj.assign(V, {});
    for (auto& e : E) g.adj[e.first].push_back({e.second, 1.0});
    populate_costs(g, P, cp, r);
    return g;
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
    double lp_max = log_pmf(m), sum_rel = 0.0;
    for (long long k = m; k <= n; ++k) {
        double d = log_pmf(k) - lp_max;
        if (d < -50.0) break;
        sum_rel += exp(d);
    }
    double log_p = min(0.0, ln2 + lp_max + log(sum_rel));
    char buf[64];
    if (log_p > -700.0) snprintf(buf, sizeof(buf), "%.2e", exp(log_p));
    else {
        double log10_p = log_p / log(10.0);
        long long exp10 = (long long)floor(log10_p);
        double mant = pow(10.0, log10_p - (double)exp10);
        if (mant >= 9.995) { mant /= 10.0; ++exp10; }
        snprintf(buf, sizeof(buf), "%.2fe%lld", mant, exp10);
    }
    return buf;
}

static ScheduleResult run_HMDS_var(const DAG& g, long long capT, bool use_unscaled_pft, bool use_ins, int& msr_scaled_tasks) {
    const double delta = 0.1; const int ops = 2; const double lam = 5.0;
    vector<vector<double>> pft_u(g.V, vector<double>(g.P, 0.0)), pft_s(g.V, vector<double>(g.P, 0.0));
    vector<double> key(g.V, 0.0);
    msr_scaled_tasks = 0;
    for (int t = g.V - 1; t >= 0; --t) {
        int u = g.topo[t];
        double msr = -1.0;
        for (auto& e : g.adj[u]) msr = max(msr, key[e.to]);
        for (int p = 0; p < g.P; ++p) {
            double ms_u = 0.0, ms_s = 0.0;
            for (auto& e : g.adj[u]) {
                double mr_u = INF, mr_s = INF;
                for (int r = 0; r < g.P; ++r) {
                    double c = g.comm_cost(p, r, e.data_vol);
                    mr_u = min(mr_u, pft_u[e.to][r] + g.W[e.to][r] + c);
                    mr_s = min(mr_s, pft_s[e.to][r] + g.W[e.to][r] + c);
                }
                ms_u = max(ms_u, mr_u); ms_s = max(ms_s, mr_s);
            }
            pft_u[u][p] = ms_u; pft_s[u][p] = ms_s;
        }
        double avg_s = accumulate(pft_s[u].begin(), pft_s[u].end(), 0.0) / g.P;
        key[u] = avg_s;
        if (!g.adj[u].empty() && key[u] < msr) {
            msr_scaled_tasks++;
            if (key[u] > 1e-12) {
                double scale = (msr + delta) / key[u];
                for (int p = 0; p < g.P; ++p) pft_s[u][p] *= scale;
            }
            key[u] = msr + delta;
        }
    }
    const auto& pft = use_unscaled_pft ? pft_u : pft_s;
    vector<int> order = get_valid_task_order(g, key);
    Slots slots(g.P); vector<int> proc(g.V, 0); vector<double> ast(g.V, 0), aft(g.V, 0);
    double msl = INF; bool firstDone = false, stop = false;
    long long nodes = 0, budget = capT * (long long)g.V;
    ScheduleResult best;
    struct Cand { int p; double est, eft, oeft; };

    auto rec = [&](auto& self, int idx) -> void {
        if (stop) return;
        if (firstDone && nodes >= budget) { stop = true; return; }
        ++nodes;
        if (idx == g.V) {
            double ms = *max_element(aft.begin(), aft.end());
            if (!firstDone || ms < msl - 1e-12) {
                msl = ms; best.makespan = ms; best.proc = proc; best.ast = ast; best.aft = aft;
            }
            firstDone = true; return;
        }
        int u = order[idx];
        Cand cs[MAXP];
        for (int p = 0; p < g.P; ++p) {
            double est = use_ins ? est_insertion(g, u, p, slots, proc, aft)
                                 : est_append(g, u, p, slots, proc, aft);
            double eft = est + g.W[u][p];
            cs[p] = {p, est, eft, eft + pft[u][p]};
        }
        int lim = min(ops, g.P);
        for (int i = 0; i < lim; ++i) {
            int m = i;
            for (int j = i + 1; j < g.P; ++j)
                if (cs[j].oeft < cs[m].oeft || (cs[j].oeft == cs[m].oeft && cs[j].p < cs[m].p)) m = j;
            swap(cs[i], cs[m]);
        }
        double limit = cs[0].oeft * (1.0 + lam / 100.0);
        for (int i = 0; i < lim; ++i) {
            if (msl < INF && cs[i].oeft >= msl - 1e-9) break;
            if (cs[i].oeft > limit + 1e-9) break;
            int p = cs[i].p;
            proc[u] = p; ast[u] = cs[i].est; aft[u] = cs[i].eft;
            int pos = insert_slot(slots[p], cs[i].est, cs[i].eft);
            self(self, idx + 1);
            slots[p].erase(slots[p].begin() + pos);
            if (stop) return;
        }
    };
    rec(rec, 0);
    best.nodes = nodes;
    return best;
}

enum CpaMode {
    M_SEEDS_ONLY,
    M_1STG_UNIF_5,
    M_1STG_UNIF_6,
    M_1STG_UNIF_75,
    M_1STG_ACP_5,
    M_SINGLE_OH,
    M_3STG_NOACP_NOTAIL,
    M_3STG_TAIL_ONLY,
    M_3STG_ACP_ONLY,
    M_2STG_NO3,
    M_FULL
};

static ScheduleResult run_CPA_ablation(const DAG& g, long long capT, CpaMode mode) {
    const double delta = 0.1; const int ops_base = 2; const double lam_base = 5.0;
    const long long total_budget = capT * (long long)g.V;
    long long nodes_used = 0;

    vector<vector<double>> pft_unscaled(g.V, vector<double>(g.P, 0.0)), pft_scaled(g.V, vector<double>(g.P, 0.0));
    vector<double> key_minW(g.V, 0.0), key_avgW(g.V, 0.0), key_hmds(g.V, 0.0);

    for (int t = g.V - 1; t >= 0; --t) {
        int u = g.topo[t];
        double msr_minW = -1.0, msr_avgW = -1.0, msr_hmds = -1.0;
        for (auto& e : g.adj[u]) {
            msr_minW = max(msr_minW, key_minW[e.to]);
            msr_avgW = max(msr_avgW, key_avgW[e.to]);
            msr_hmds = max(msr_hmds, key_hmds[e.to]);
        }
        for (int p = 0; p < g.P; ++p) {
            double ms_u = 0.0, ms_s = 0.0;
            for (auto& e : g.adj[u]) {
                double mr_u = INF, mr_s = INF;
                for (int r = 0; r < g.P; ++r) {
                    double c = g.comm_cost(p, r, e.data_vol);
                    mr_u = min(mr_u, pft_unscaled[e.to][r] + g.W[e.to][r] + c);
                    mr_s = min(mr_s, pft_scaled[e.to][r] + g.W[e.to][r] + c);
                }
                ms_u = max(ms_u, mr_u); ms_s = max(ms_s, mr_s);
            }
            pft_unscaled[u][p] = ms_u; pft_scaled[u][p] = ms_s;
        }
        double avg_u = accumulate(pft_unscaled[u].begin(), pft_unscaled[u].end(), 0.0) / g.P;
        double avg_s = accumulate(pft_scaled[u].begin(), pft_scaled[u].end(), 0.0) / g.P;
        double min_w = *min_element(g.W[u].begin(), g.W[u].end());
        double avg_w = accumulate(g.W[u].begin(), g.W[u].end(), 0.0) / g.P;
        bool hasSucc = !g.adj[u].empty();

        key_minW[u] = min_w + avg_u;
        if (hasSucc && key_minW[u] <= msr_minW) key_minW[u] = msr_minW + delta;
        key_avgW[u] = avg_w + avg_u;
        if (hasSucc && key_avgW[u] <= msr_avgW) key_avgW[u] = msr_avgW + delta;
        key_hmds[u] = avg_s;
        if (hasSucc && key_hmds[u] < msr_hmds) {
            if (key_hmds[u] > 1e-12) {
                double scale = (msr_hmds + delta) / key_hmds[u];
                for (int p = 0; p < g.P; ++p) pft_scaled[u][p] *= scale;
            }
            key_hmds[u] = msr_hmds + delta;
        }
    }

    vector<int> ord_minW = get_valid_task_order(g, key_minW);
    vector<int> ord_avgW = get_valid_task_order(g, key_avgW);
    vector<int> ord_hmds = get_valid_task_order(g, key_hmds);

    ScheduleResult best;
    int best_ord_id = 0;
    if (mode == M_SINGLE_OH) {
        best = list_schedule_by_eft_like(g, ord_hmds, &pft_unscaled, true);
        nodes_used += g.V;
        best_ord_id = 2;
    } else {
        best = list_schedule_by_eft_like(g, ord_minW, &pft_unscaled, true);
        nodes_used += g.V; best_ord_id = 0;
        auto try_seed = [&](const vector<int>& ord, const vector<vector<double>>& tbl, bool ins, int oid) {
            if (nodes_used + g.V > total_budget) return;
            ScheduleResult cand = list_schedule_by_eft_like(g, ord, &tbl, ins);
            nodes_used += g.V;
            if (cand.makespan < best.makespan - 1e-12) { best = cand; best_ord_id = oid; }
        };
        try_seed(ord_avgW, pft_unscaled, true, 1);
        try_seed(ord_hmds, pft_unscaled, true, 2);
        try_seed(ord_hmds, pft_scaled,   true, 2);
        try_seed(ord_hmds, pft_scaled,   false, 2);
    }

    if (mode == M_SEEDS_ONLY) { best.nodes = nodes_used; return best; }

    vector<int> primary_order = (best_ord_id == 0) ? ord_minW : (best_ord_id == 1 ? ord_avgW : ord_hmds);
    vector<int> secondary_order = (best_ord_id == 2) ? ord_minW : ord_hmds;

    vector<char> onAcp(g.V, 0);
    auto updateAcp = [&](const ScheduleResult& s) {
        fill(onAcp.begin(), onAcp.end(), 0);
        int cur = (int)(max_element(s.aft.begin(), s.aft.end()) - s.aft.begin());
        while (cur != -1) {
            onAcp[cur] = 1; int nxt = -1;
            for (auto& pr : g.rev_adj[cur]) {
                if (onAcp[pr.first]) continue;
                double arr = s.aft[pr.first] + g.comm_cost(s.proc[pr.first], s.proc[cur], pr.second);
                if (fabs(arr - s.ast[cur]) <= 1e-6 * max(1.0, s.ast[cur])) { nxt = pr.first; break; }
            }
            if (nxt == -1) {
                for (int v = 0; v < g.V; ++v)
                    if (!onAcp[v] && s.proc[v] == s.proc[cur] &&
                        fabs(s.aft[v] - s.ast[cur]) <= 1e-6 * max(1.0, s.ast[cur])) { nxt = v; break; }
            }
            cur = nxt;
        }
    };
    updateAcp(best);
    double msl = best.makespan;

    Slots slots(g.P); vector<int> proc(g.V, 0); vector<double> ast(g.V, 0), aft(g.V, 0);
    struct Cand { int p; double est, eft, oeft; };

    auto run_dfbb_stage = [&](const vector<int>& ord, bool use_acp_widen, bool use_tail_prune,
                              int base_ops, double base_lambda, long long stage_limit) {
        for (int p = 0; p < g.P; ++p) slots[p].clear();
        bool stop_stage = false;
        auto rec = [&](auto& self, int idx) -> void {
            if (stop_stage) return;
            if (nodes_used >= stage_limit) { stop_stage = true; return; }
            ++nodes_used;
            if (idx == g.V) {
                double ms = *max_element(aft.begin(), aft.end());
                if (ms < msl - 1e-12) {
                    msl = ms; best.makespan = ms; best.proc = proc; best.ast = ast; best.aft = aft;
                    if (use_acp_widen || use_tail_prune) updateAcp(best);
                }
                return;
            }
            int u = ord[idx];
            Cand cs[MAXP];
            for (int p = 0; p < g.P; ++p) {
                double rdy = data_ready_time(g, u, p, proc, aft);
                if (rdy + g.W[u][p] + pft_unscaled[u][p] >= msl - 1e-9) { cs[p] = {p, INF, INF, INF}; continue; }
                double est = est_insertion_from(slots[p], rdy, g.W[u][p]);
                double eft = est + g.W[u][p];
                cs[p] = {p, est, eft, eft + pft_unscaled[u][p]};
            }
            int lim = base_ops; double lam = base_lambda;
            if (onAcp[u]) {
                if (use_acp_widen) { lim = min(base_ops + 1, g.P); lam = base_lambda * 1.5; }
            } else if (use_tail_prune && idx >= (2 * g.V) / 3) {
                lim = 1;
            }
            lim = min(lim, g.P);
            for (int i = 0; i < lim; ++i) {
                int m = i;
                for (int j = i + 1; j < g.P; ++j)
                    if (cs[j].oeft < cs[m].oeft || (cs[j].oeft == cs[m].oeft && cs[j].p < cs[m].p)) m = j;
                swap(cs[i], cs[m]);
            }
            if (cs[0].oeft >= INF) return;
            double limit = cs[0].oeft * (1.0 + lam / 100.0);
            for (int i = 0; i < lim; ++i) {
                if (cs[i].oeft >= msl - 1e-9) break;
                if (i > 0 && cs[i].oeft > limit + 1e-9) break;
                int p = cs[i].p;
                proc[u] = p; ast[u] = cs[i].est; aft[u] = cs[i].eft;
                int pos = insert_slot(slots[p], cs[i].est, cs[i].eft);
                self(self, idx + 1);
                slots[p].erase(slots[p].begin() + pos);
                if (stop_stage) return;
            }
        };
        rec(rec, 0);
    };

    if (mode == M_1STG_UNIF_5)  run_dfbb_stage(primary_order, false, false, ops_base, 5.0, total_budget);
    else if (mode == M_1STG_UNIF_6)  run_dfbb_stage(primary_order, false, false, ops_base, 6.0, total_budget);
    else if (mode == M_1STG_UNIF_75) run_dfbb_stage(primary_order, false, false, ops_base, 7.5, total_budget);
    else if (mode == M_1STG_ACP_5)   run_dfbb_stage(primary_order, true,  true,  ops_base, 5.0, total_budget);
    else {
        long long stage1_cap = max((long long)g.V * 8, (total_budget * 60) / 100);
        bool s1_widen = (mode == M_SINGLE_OH || mode == M_3STG_ACP_ONLY || mode == M_2STG_NO3 || mode == M_FULL);
        bool s1_tail  = (mode == M_SINGLE_OH || mode == M_3STG_TAIL_ONLY || mode == M_2STG_NO3 || mode == M_FULL);
        run_dfbb_stage(primary_order, s1_widen, s1_tail, ops_base, lam_base, min(total_budget, stage1_cap));
        if (nodes_used < total_budget) {
            long long stage2_cap = (mode == M_SINGLE_OH) ? total_budget : max(nodes_used, (total_budget * 85) / 100);
            run_dfbb_stage(primary_order, false, false, ops_base, lam_base + 1.0, min(total_budget, stage2_cap));
        }
        if (mode != M_SINGLE_OH && mode != M_2STG_NO3 && nodes_used < total_budget) {
            run_dfbb_stage(secondary_order, false, false, ops_base, lam_base, total_budget);
        }
    }
    best.nodes = nodes_used;
    return best;
}

static void run_suite(const string& name, const vector<DAG>& dags) {
    const int NV = 15;
    const char* VNAMES[NV] = {
        "HMDS_Bl", "HMDS (scaled, append)", "HMDS + Unscaled PFTu", "HMDS + Insertion (PFTu)",
        "CPA-HS (Seeds 1-5)", "CPA-HS (1-Stg Unif 5%)", "CPA-HS (1-Stg Unif 6%)",
        "CPA-HS (1-Stg Unif 7.5%)", "CPA-HS (1-Stg ACP+Tail 5%)", "CPA-HS (Single-Order O_h)",
        "CPA-HS (3-Stg noACP/noTail)", "CPA-HS (3-Stg Tail only)", "CPA-HS (3-Stg ACP only)",
        "CPA-HS (Stg 1+2, no Stg 3)", "CPA-HS (Full 3-Stage)"
    };
    int N = (int)dags.size();
    vector<vector<double>> slrs(NV, vector<double>(N));
    vector<vector<long long>> nds(NV, vector<long long>(N));
    vector<int> msr_any(N, 0), msr_cnt(N, 0), total_v(N, 0);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 8)
#endif
    for (int i = 0; i < N; ++i) {
        const DAG& g = dags[i];
        double cpm = compute_cp_min(g);
        total_v[i] = g.V;
        int dummy = 0;
        auto run_v = [&](int k, ScheduleResult r) { slrs[k][i] = r.makespan / cpm; nds[k][i] = r.nodes; };
        run_v(0, run_HMDS_Bl(g, 1024));
        int m = 0; run_v(1, run_HMDS_var(g, 1024, false, false, m)); msr_cnt[i] = m; msr_any[i] = (m > 0);
        run_v(2, run_HMDS_var(g, 1024, true, false, dummy));
        run_v(3, run_HMDS_var(g, 1024, true, true, dummy));
        run_v(4, run_CPA_ablation(g, 1024, M_SEEDS_ONLY));
        run_v(5, run_CPA_ablation(g, 1024, M_1STG_UNIF_5));
        run_v(6, run_CPA_ablation(g, 1024, M_1STG_UNIF_6));
        run_v(7, run_CPA_ablation(g, 1024, M_1STG_UNIF_75));
        run_v(8, run_CPA_ablation(g, 1024, M_1STG_ACP_5));
        run_v(9, run_CPA_ablation(g, 1024, M_SINGLE_OH));
        run_v(10, run_CPA_ablation(g, 1024, M_3STG_NOACP_NOTAIL));
        run_v(11, run_CPA_ablation(g, 1024, M_3STG_TAIL_ONLY));
        run_v(12, run_CPA_ablation(g, 1024, M_3STG_ACP_ONLY));
        run_v(13, run_CPA_ablation(g, 1024, M_2STG_NO3));
        run_v(14, run_CPA_ablation(g, 1024, M_FULL));
    }

    int any_msr = accumulate(msr_any.begin(), msr_any.end(), 0);
    long long tot_msr = accumulate(msr_cnt.begin(), msr_cnt.end(), 0LL);
    long long tot_v = accumulate(total_v.begin(), total_v.end(), 0LL);

    printf("\n================ EXACT-SEED 15-VARIANT ABLATION: %s (n=%d) ================\n", name.c_str(), N);
    printf("MSR scaling fired in %d/%d graphs (%.2f%%), %lld/%lld tasks (%.2f%%)\n",
           any_msr, N, 100.0 * any_msr / N, tot_msr, tot_v, 100.0 * tot_msr / tot_v);
    double hmds_slr = accumulate(slrs[1].begin(), slrs[1].end(), 0.0) / N;
    for (int k = 0; k < NV; ++k) {
        double avg_slr = accumulate(slrs[k].begin(), slrs[k].end(), 0.0) / N;
        double avg_nd = (double)accumulate(nds[k].begin(), nds[k].end(), 0LL) / N;
        long long w = 0, t = 0, l = 0;
        for (int i = 0; i < N; ++i) {
            if (slrs[k][i] < slrs[1][i] - 1e-9) w++;
            else if (slrs[k][i] > slrs[1][i] + 1e-9) l++;
            else t++;
        }
        printf("%-28s  %.4f  %+6.2f%%  W/T/L=%5.1f/%5.1f/%5.1f  Nodes=%7.0f\n",
               VNAMES[k], avg_slr, 100.0 * (hmds_slr - avg_slr) / hmds_slr,
               100.0 * w / N, 100.0 * t / N, 100.0 * l / N, avg_nd);
    }
    auto pc = [&](int a, int b) {
        long long w = 0, t = 0, l = 0;
        for (int i = 0; i < N; ++i) {
            if (slrs[a][i] < slrs[b][i] - 1e-9) w++;
            else if (slrs[a][i] > slrs[b][i] + 1e-9) l++;
            else t++;
        }
        printf("  Direct %s vs %s: %.1f / %.1f / %.1f  (p=%s)\n",
               VNAMES[a], VNAMES[b], 100.0 * w / N, 100.0 * t / N, 100.0 * l / N,
               format_sign_test_p(w, l).c_str());
    };
    pc(14, 9);  // Full vs Single-Order O_h
    pc(12, 10); // ACP widen only vs noACP/noTail
    pc(11, 10); // Tail prune only vs noACP/noTail
    pc(14, 12); // Full vs ACP widen only (marginal tail pruning)
    pc(14, 10); // Full vs noACP/noTail
    pc(14, 13); // Full vs Stg 1+2
}

int main(int argc, char** argv) {
    string which = (argc > 1) ? argv[1] : "ge_epi";
    int n_rnd = (argc > 2) ? atoi(argv[2]) : 2000;
    vector<double> Vs{10,20,30,40,50}, As{0.5,1,2}, Ps{4,8,16,32},
        Wds{40,80,120,160,200}, Sgs{10,20,30}, Bs{0.1,0.25,0.5,0.75,1},
        CCRs{0.1,0.5,1,2,5}, Bws{5,10}, Nus{6,7,8,9,10}, Ths{6,7,8,9,10};
    uint64_t seed = 2021106ULL;
    enum { S_RANDOM = 0, S_GE = 1, S_GELARGE = 2, S_EPI = 3 };
    auto base = [&](int s, int id) {
        return splitmix64(seed ^ splitmix64((uint64_t)(s + 1) * 0x1000003ULL + (uint64_t)id));
    };

    if (which == "random") {
        vector<DAG> rnd; rnd.reserve(n_rnd);
        for (int i = 0; i < n_rnd; ++i) {
            Rng r(base(S_RANDOM, i));
            int V = (int)r.pick(Vs); double alpha = r.pick(As); int P = (int)r.pick(Ps);
            CostParams cp{r.pick(Wds), r.pick(Sgs), r.pick(Bs), r.pick(CCRs), r.pick(Bws), 0.0};
            rnd.push_back(gen_random(V, P, alpha, cp, r));
        }
        run_suite("RANDOM DAGs (exact first " + to_string(n_rnd) + ")", rnd);
    } else {
        vector<DAG> ge; int id = 0;
        for (double nu : Nus) for (double P : Ps) for (double ccr : CCRs) for (double beta : Bs) for (int k = 0; k < 2; ++k, ++id) {
            Rng r(base(S_GE, id));
            CostParams cp{r.pick(Wds), r.pick(Sgs), beta, ccr, r.pick(Bws), 0.0};
            ge.push_back(gen_gauss((int)nu, (int)P, cp, r));
        }
        run_suite("GAUSSIAN ELIMINATION (exact 1000)", ge);

        vector<DAG> epi; id = 0;
        for (double th : Ths) for (double P : Ps) for (double ccr : CCRs) for (double beta : Bs) for (int k = 0; k < 2; ++k, ++id) {
            Rng r(base(S_EPI, id));
            CostParams cp{r.pick(Wds), r.pick(Sgs), beta, ccr, r.pick(Bws), 0.0};
            epi.push_back(gen_epi((int)th, (int)P, cp, r));
        }
        run_suite("EPIGENOMICS (exact 1000)", epi);
    }
    return 0;
}
