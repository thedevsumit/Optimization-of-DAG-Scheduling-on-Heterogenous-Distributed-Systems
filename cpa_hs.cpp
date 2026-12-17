// =============================================================================
// cpa_hs.cpp  --  Algorithm 8: Proposed CPA-HS (Critical-Path Aware Hybrid Scheduler)
//                 1. Unscaled Admissible PFT Lower Bound (fixes MSR scaling inflation)
//                 2. Idle-Slot Insertion EST (reclaims communication-induced idle gaps)
//                 3. Multi-Order Initial Seed + Multi-Stage ACP-Guided DFBB within capT * |V|
//                 Assigned to: Student 5 (alongside main_bench.cpp)
// =============================================================================
#include "common.hpp"

ScheduleResult run_CPA_HS(const DAG& g, long long capT, int ops_base, double lam_base) {
    const double delta = 0.1;
    const long long total_budget = capT * (long long)g.V;
    long long nodes_used = 0;

    vector<vector<double>> pft_unscaled(g.V, vector<double>(g.P, 0.0));
    vector<vector<double>> pft_scaled(g.V, vector<double>(g.P, 0.0));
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
                ms_u = max(ms_u, mr_u);
                ms_s = max(ms_s, mr_s);
            }
            pft_unscaled[u][p] = ms_u;
            pft_scaled[u][p] = ms_s;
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
            double scale = (msr_hmds + delta) / key_hmds[u];
            for (int p = 0; p < g.P; ++p) pft_scaled[u][p] *= scale;
            key_hmds[u] = msr_hmds + delta;
        }
    }

    vector<int> ord_minW = get_valid_task_order(g, key_minW);
    vector<int> ord_avgW = get_valid_task_order(g, key_avgW);
    vector<int> ord_hmds = get_valid_task_order(g, key_hmds);

    ScheduleResult best = list_schedule_by_eft_like(g, ord_minW, &pft_unscaled, true);
    nodes_used += g.V;
    int best_ord_id = 0;

    auto try_seed = [&](const vector<int>& ord, const vector<vector<double>>& tbl, bool ins, int oid) {
        if (nodes_used + g.V > total_budget) return;
        ScheduleResult cand = list_schedule_by_eft_like(g, ord, &tbl, ins);
        nodes_used += g.V;
        if (cand.makespan < best.makespan - 1e-12) {
            best = cand;
            best_ord_id = oid;
        }
    };
    try_seed(ord_avgW, pft_unscaled, true, 1);
    try_seed(ord_hmds, pft_unscaled, true, 2);
    try_seed(ord_hmds, pft_scaled,   true, 2);
    try_seed(ord_hmds, pft_scaled,   false, 2); // Seed 5 reproduces HMDS_Bl up to tie-breaking when capT >= 5.

    vector<int> primary_order = (best_ord_id == 0) ? ord_minW : (best_ord_id == 1 ? ord_avgW : ord_hmds);
    vector<int> secondary_order = (best_ord_id == 2) ? ord_minW : ord_hmds;

    vector<char> onAcp(g.V, 0);
    auto updateAcp = [&](const ScheduleResult& s) {
        fill(onAcp.begin(), onAcp.end(), 0);
        int cur = (int)(max_element(s.aft.begin(), s.aft.end()) - s.aft.begin());
        while (cur != -1) {
            onAcp[cur] = 1;
            int nxt = -1;
            for (auto& pr : g.rev_adj[cur]) {
                double arr = s.aft[pr.first] + g.comm_cost(s.proc[pr.first], s.proc[cur], pr.second);
                if (fabs(arr - s.ast[cur]) <= 1e-6 * max(1.0, s.ast[cur])) {
                    nxt = pr.first;
                    break;
                }
            }
            if (nxt == -1) {
                for (int v = 0; v < g.V; ++v)
                    if (v != cur && s.proc[v] == s.proc[cur] &&
                        fabs(s.aft[v] - s.ast[cur]) <= 1e-6 * max(1.0, s.ast[cur])) {
                        nxt = v;
                        break;
                    }
            }
            cur = nxt;
        }
    };
    updateAcp(best);
    double msl = best.makespan;

    Slots slots(g.P);
    vector<int> proc(g.V, 0);
    vector<double> ast(g.V, 0), aft(g.V, 0);
    struct Cand { int p; double est, eft, oeft; };

    auto run_dfbb_stage = [&](const vector<int>& ord,
                              const vector<vector<double>>& guide_pft,
                              bool acp_focused,
                              int base_ops,
                              double base_lambda,
                              long long stage_limit) {
        for (int p = 0; p < g.P; ++p) slots[p].clear();
        bool stop_stage = false;

        auto rec = [&](auto& self, int idx) -> void {
            if (stop_stage) return;
            if (nodes_used >= stage_limit) { stop_stage = true; return; }
            ++nodes_used;

            if (idx == g.V) {
                double ms = *max_element(aft.begin(), aft.end());
                if (ms < msl - 1e-12) {
                    msl = ms;
                    best.makespan = ms;
                    best.proc = proc;
                    best.ast = ast;
                    best.aft = aft;
                    updateAcp(best);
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
                cs[p] = {p, est, eft, eft + guide_pft[u][p]};
            }

            int lim = base_ops;
            double lam = base_lambda;
            if (acp_focused) {
                if (onAcp[u]) {
                    lim = min(base_ops + 1, g.P);   // default 2+1 = 3
                    lam = base_lambda * 1.5;        // default 5.0*1.5 = 7.5
                } else if (idx >= (2 * g.V) / 3) {
                    lim = 1;
                }
            }
            lim = min(lim, g.P);

            for (int i = 0; i < lim; ++i) {
                int m = i;
                for (int j = i + 1; j < g.P; ++j)
                    if (cs[j].oeft < cs[m].oeft || (cs[j].oeft == cs[m].oeft && cs[j].p < cs[m].p))
                        m = j;
                swap(cs[i], cs[m]);
            }

            double limit = cs[0].oeft * (1.0 + lam / 100.0);
            for (int i = 0; i < lim; ++i) {
                double lb = cs[i].eft + pft_unscaled[u][cs[i].p];
                if (lb >= msl - 1e-9) continue;
                if (i > 0 && cs[i].oeft > limit + 1e-9) break;

                int p = cs[i].p;
                proc[u] = p;
                ast[u] = cs[i].est;
                aft[u] = cs[i].eft;
                int pos = insert_slot(slots[p], cs[i].est, cs[i].eft);
                self(self, idx + 1);
                slots[p].erase(slots[p].begin() + pos);
                if (stop_stage) return;
            }
        };
        rec(rec, 0);
    };

    long long stage1_cap = max((long long)g.V * 8, (total_budget * 60) / 100);
    run_dfbb_stage(primary_order, pft_unscaled, true, ops_base, lam_base, min(total_budget, stage1_cap));

    if (nodes_used < total_budget) {
        long long stage2_cap = max(nodes_used, (total_budget * 85) / 100);
        run_dfbb_stage(primary_order, pft_unscaled, false, ops_base, lam_base + 1.0, min(total_budget, stage2_cap));
    }

    if (nodes_used < total_budget) {
        run_dfbb_stage(secondary_order, pft_unscaled, false, ops_base, lam_base, total_budget);
    }

    best.nodes = nodes_used;
    return best;
}
