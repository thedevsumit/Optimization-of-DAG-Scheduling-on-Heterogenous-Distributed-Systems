// =============================================================================
// peft.cpp  --  Algorithm 2: PEFT (Predict Earliest Finish Time)
//               Reference: Arabnejad & Barbosa, IEEE TPDS 2014 [3]
//               Assigned to: Student 2 (alongside psls.cpp)
// =============================================================================
#include "common.hpp"

ScheduleResult run_PEFT(const DAG& g) {
    vector<vector<double>> oct(g.V, vector<double>(g.P, 0.0));
    vector<double> rank_oct(g.V, 0.0);
    for (int t = g.V - 1; t >= 0; --t) {
        int u = g.topo[t];
        for (int p = 0; p < g.P; ++p) {
            double ms = 0.0;
            for (auto& e : g.adj[u]) {
                double avg_c = g.avg_comm_cost(e.data_vol), mp = INF;
                for (int r = 0; r < g.P; ++r)
                    mp = min(mp, oct[e.to][r] + g.W[e.to][r] + (p == r ? 0.0 : avg_c));
                ms = max(ms, mp);
            }
            oct[u][p] = ms;
        }
        rank_oct[u] = accumulate(oct[u].begin(), oct[u].end(), 0.0) / g.P;
    }
    return list_schedule_by_eft_like(g, get_valid_task_order(g, rank_oct), &oct, true);
}
