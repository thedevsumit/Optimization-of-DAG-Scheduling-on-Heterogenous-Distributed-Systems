// =============================================================================
// ppts.cpp  --  Algorithm 4: PPTS (Predict Priority Task Scheduling)
//               Reference: Djigal et al., IEEE TPDS / ICPP 2019 [12]
//               Assigned to: Student 3 (alongside common.hpp)
// =============================================================================
#include "common.hpp"

ScheduleResult run_PPTS(const DAG& g) {
    vector<vector<double>> pcm(g.V, vector<double>(g.P, 0.0));
    vector<double> rank(g.V, 0.0);
    for (int t = g.V - 1; t >= 0; --t) {
        int u = g.topo[t];
        for (int p = 0; p < g.P; ++p) {
            if (g.adj[u].empty()) {
                pcm[u][p] = g.W[u][p];
                continue;
            }
            double ms = 0.0;
            for (auto& e : g.adj[u]) {
                double avg_c = g.avg_comm_cost(e.data_vol), mp = INF;
                for (int r = 0; r < g.P; ++r)
                    mp = min(mp, pcm[e.to][r] + g.W[u][p] + g.W[e.to][r] + (p == r ? 0.0 : avg_c));
                ms = max(ms, mp);
            }
            pcm[u][p] = ms;
        }
        rank[u] = accumulate(pcm[u].begin(), pcm[u].end(), 0.0) / g.P;
    }
    vector<vector<double>> bonus(g.V, vector<double>(g.P));
    for (int u = 0; u < g.V; ++u)
        for (int p = 0; p < g.P; ++p) bonus[u][p] = pcm[u][p] - g.W[u][p];
    return list_schedule_by_eft_like(g, get_valid_task_order(g, rank), &bonus, true);
}
