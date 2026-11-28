// =============================================================================
// palg.cpp  --  Algorithm 3: PALG (Lookahead Child-EFT List Scheduler)
//               Reference: AlEbrahim & Ahmad, J. Supercomputing 2017 [2]
//               Assigned to: Student 1 (alongside heft.cpp)
// =============================================================================
#include "common.hpp"

ScheduleResult run_PALG(const DAG& g) {
    vector<double> rank_u(g.V, 0.0);
    for (int t = g.V - 1; t >= 0; --t) {
        int u = g.topo[t];
        double avg_w = accumulate(g.W[u].begin(), g.W[u].end(), 0.0) / g.P, ms = 0.0;
        for (auto& e : g.adj[u]) ms = max(ms, g.avg_comm_cost(e.data_vol) + rank_u[e.to]);
        rank_u[u] = avg_w + ms;
    }
    vector<int> order = get_valid_task_order(g, rank_u);
    ScheduleResult res;
    init_result(res, g.V);
    Slots slots(g.P);
    for (int u : order) {
        int bp = 0;
        double bscore = INF, beft = INF, best = 0;
        for (int p = 0; p < g.P; ++p) {
            double est = est_insertion(g, u, p, slots, res.proc, res.aft);
            double eft = est + g.W[u][p], mce = eft;
            for (auto& e : g.adj[u]) {
                double mv = INF;
                for (int r = 0; r < g.P; ++r)
                    mv = min(mv, eft + g.comm_cost(p, r, e.data_vol) + g.W[e.to][r]);
                mce = max(mce, mv);
            }
            if (mce < bscore - 1e-9 || (fabs(mce - bscore) <= 1e-9 && eft < beft)) {
                bscore = mce;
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
