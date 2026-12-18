// =============================================================================
// hmds.cpp  --  Algorithm 7: HMDS (Bounded Depth-First Branch-and-Bound)
//               Reference: Senapati, Sarkar, Karfa, ACM TECS 2021 (Alg. 1, 3, 4)
//               Assigned to: Student 4 (alongside hmds_bl.cpp)
// =============================================================================
#include "common.hpp"

struct Cand { int p; double est, eft, oeft; };

void HMDSEngine::prepare() {
    pft.assign(g.V, vector<double>(g.P, 0.0));
    key.assign(g.V, 0.0);
    for (int t = g.V - 1; t >= 0; --t) {
        int u = g.topo[t];
        double msr = -1.0;
        for (auto& e : g.adj[u]) msr = max(msr, key[e.to]);
        for (int p = 0; p < g.P; ++p) {
            double ms = 0.0;
            for (auto& e : g.adj[u]) {
                double mr = INF;
                for (int r = 0; r < g.P; ++r)
                    mr = min(mr, pft[e.to][r] + g.W[e.to][r] + g.comm_cost(p, r, e.data_vol));
                ms = max(ms, mr);
            }
            pft[u][p] = ms;
        }
        double avg = accumulate(pft[u].begin(), pft[u].end(), 0.0) / g.P;
        bool hasSucc = !g.adj[u].empty();
        key[u] = avg;
        if (hasSucc && key[u] < msr) {
            if (key[u] > 1e-12) {
                double scale = (msr + c.delta) / key[u];
                for (int p = 0; p < g.P; ++p) pft[u][p] *= scale;
            }
            key[u] = msr + c.delta;
        }
    }
    order = get_valid_task_order(g, key);
    slots.assign(g.P, {});
    proc.assign(g.V, 0);
    ast.assign(g.V, 0);
    aft.assign(g.V, 0);
    budget = c.capT * (long long)g.V;
}

void HMDSEngine::rec(int idx) {
    if (stop) return;
    if (firstDone && nodes >= budget) { stop = true; return; }
    if (firstDone && deadline_us >= 0.0 &&
        ((deadline_us < 500.0 && (nodes & 7) == 0) || (nodes & 63) == 0) &&
        chrono::duration<double, micro>(chrono::steady_clock::now() - t_begin).count() >= deadline_us) {
        stop = true; return;
    }
    ++nodes;
    if (idx == g.V) {
        double ms = *max_element(aft.begin(), aft.end());
        bool improved = !firstDone || ms < msl - 1e-12;
        if (improved) {
            msl = ms;
            best.makespan = ms;
            best.proc = proc;
            best.ast = ast;
            best.aft = aft;
        }
        firstDone = true;
        return;
    }
    int u = order[idx];
    Cand cs[MAXP];
    for (int p = 0; p < g.P; ++p) {
        double est = est_append(g, u, p, slots, proc, aft);
        double eft = est + g.W[u][p];
        cs[p] = {p, est, eft, eft + pft[u][p]};
    }
    int lim = min(c.ops, g.P);
    for (int i = 0; i < lim; ++i) {
        int m = i;
        for (int j = i + 1; j < g.P; ++j)
            if (cs[j].oeft < cs[m].oeft || (cs[j].oeft == cs[m].oeft && cs[j].p < cs[m].p))
                m = j;
        swap(cs[i], cs[m]);
    }
    double limit = cs[0].oeft * (1.0 + c.lambda / 100.0);
    for (int i = 0; i < lim; ++i) {
        if (msl < INF && cs[i].oeft >= msl - 1e-9) break;
        if (cs[i].oeft > limit + 1e-9) break;
        int p = cs[i].p;
        proc[u] = p;
        ast[u] = cs[i].est;
        aft[u] = cs[i].eft;
        int pos = insert_slot(slots[p], cs[i].est, cs[i].eft);
        rec(idx + 1);
        slots[p].erase(slots[p].begin() + pos);
        if (stop) return;
    }
}

ScheduleResult HMDSEngine::run() {
    t_begin = chrono::steady_clock::now();
    prepare();
    rec(0);
    best.nodes = nodes;
    return best;
}

Cfg cfg_hmds(long long cap) {
    return {2, 5.0, 0.1, cap};
}

ScheduleResult run_HMDS(const DAG& g, long long capT, double deadline_us) {
    HMDSEngine e(g, cfg_hmds(capT));
    e.deadline_us = deadline_us;
    return e.run();
}
