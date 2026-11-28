// =============================================================================
// hmds_bl.cpp  --  Algorithm 6: HMDS_Bl (Baseline Greedy OEFT with PFT & MSR)
//                  Reference: Senapati, Sarkar, Karfa, ACM TECS 2021 (Alg. 1 + 2)
//                  Assigned to: Student 4 (alongside hmds.cpp)
// =============================================================================
#include "common.hpp"

Cfg cfg_hmds_bl(long long cap) {
    return {1, 5.0, 0.1, cap};
}

ScheduleResult run_HMDS_Bl(const DAG& g, long long capT) {
    HMDSEngine e(g, cfg_hmds_bl(capT));
    return e.run();
}
