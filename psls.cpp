// =============================================================================
// psls.cpp  --  Algorithm 5: PSLS (Pre-scheduling Guided Lookahead Scheduler)
//               Reference: Zhao et al., IEEE ISPA 2019 [44]
//               Assigned to: Student 2 (alongside peft.cpp)
// =============================================================================
#include "common.hpp"

ScheduleResult run_PSLS(const DAG& g) {
    ScheduleResult pre = run_PEFT(g);
    vector<vector<double>> pt(g.V, vector<double>(g.P, 0.0));
    vector<double> rank(g.V, 0.0);
    for (int t = g.V - 1; t >= 0; --t) {
        int u = g.topo[t];
        for (int p = 0; p < g.P; ++p) {
            double ms = 0.0;
            for (auto& e : g.adj[u]) {
                int rp = pre.proc[e.to];
                ms = max(ms, pt[e.to][rp] + g.W[e.to][rp] + g.comm_cost(p, rp, e.data_vol));
            }
            pt[u][p] = ms;
        }
        rank[u] = accumulate(pt[u].begin(), pt[u].end(), 0.0) / g.P;
    }
    return list_schedule_by_eft_like(g, get_valid_task_order(g, rank), &pt, true);
}
