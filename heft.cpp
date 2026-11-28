// =============================================================================
// heft.cpp  --  Algorithm 1: HEFT (Heterogeneous Earliest Finish Time)
//               Reference: Topcuoglu et al., IEEE TPDS 2002 [35]
//               Assigned to: Student 1 (alongside palg.cpp)
// =============================================================================
#include "common.hpp"

ScheduleResult run_HEFT(const DAG& g) {
    vector<double> rank_u(g.V, 0.0);
    for (int t = g.V - 1; t >= 0; --t) {
        int u = g.topo[t];
        double avg_w = accumulate(g.W[u].begin(), g.W[u].end(), 0.0) / g.P, ms = 0.0;
        for (auto& e : g.adj[u]) ms = max(ms, g.avg_comm_cost(e.data_vol) + rank_u[e.to]);
        rank_u[u] = avg_w + ms;
    }
    return list_schedule_by_eft_like(g, get_valid_task_order(g, rank_u), nullptr, true);
}
