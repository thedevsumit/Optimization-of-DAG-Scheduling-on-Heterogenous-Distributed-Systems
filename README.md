# CPA-HS: Critical-Path-Aware Hybrid Scheduler for DAGs on Heterogeneous Systems

CPA-HS is a bounded-search static scheduler that maps a task DAG onto heterogeneous processors to minimize makespan. It extends the depth-first branch-and-bound (DFBB) approach of **HMDS** (Senapati, Sarkar, Karfa, ACM TECS 2021) with:

1. **Admissible lower bound kept intact.** HMDS rescales its predicted-finish-time (PFT) table to repair rank order, which breaks the lower-bound property used for pruning. CPA-HS keeps the unscaled table for pruning and repairs only the priority keys.
2. **Idle-slot insertion.** Tasks can be placed into idle gaps on a processor instead of only appended at the end.
3. **Multi-order seed portfolio.** Five greedy schedules (three task orderings, with and without insertion) give a strong starting incumbent. One seed reproduces HMDS-Bl, so CPA-HS empirically matches or beats HMDS-Bl for all $\capT \ge 5$ (up to tie-breaking; smaller budgets skip Seed 5).
4. **Three-stage, critical-path-guided DFBB** under a fixed node budget `capT * |V|`:
   - Stage 1: ACP-focused (wider branching and tolerance on the traced critical chain, tail pruning)
   - Stage 2: uniform search with tolerance lambda + 1%
   - Stage 3: secondary task order

> Status: **research draft**, not peer reviewed. See [Limitations](#limitations).

## Draft

Working paper (PDF): <https://drive.google.com/drive/folders/1xhbxZ5qL3miUxJFQynhQw_05mjYYarBK?usp=sharing>

The draft contains the algorithm specification and a 3-processor, 8-task walkthrough (HEFT 54, PEFT/HMDS 59, uncapped HMDS 48, CPA-HS 40 = exact optimum, verified by exhaustive enumeration of all 61 topological orders x 3^8 mappings).

## Algorithms implemented

| Algorithm | File |
|---|---|
| HEFT, PEFT, PALG, PPTS, PSLS | baseline `.cpp` files |
| HMDS-Bl (baseline) / HMDS (DFBB) | `hmds_bl.cpp`, `hmds.cpp` |
| **CPA-HS (proposed)** | `cpa_hs.cpp` |
| Shared DAG, cost model, helpers | `common.hpp` |
| Benchmark driver | `main_bench.cpp` |

## Experimental setup

Mirrors the HMDS paper where possible. Parameters: ops = 2, lambda = 5%, capT = 1024 (node budget `capT * |V|`), delta = 0.1.

| Suite | Instances |
|---|---|
| Random DAGs (|V| = 10..50, varied alpha, CCR, heterogeneity, |P|) | 150,000 |
| Gaussian elimination | 1,000 |
| Gaussian elimination, large (|V| up to 209, |P| = 4, 8) | 108 |
| Epigenomics | 1,000 |

Baselines: HEFT, PEFT, PALG, PPTS, PSLS, HMDS-Bl, HMDS. Metric: Schedule Length Ratio (SLR = makespan / critical-path lower bound), plus pairwise better / equal / worse counts.

## Results (summary)

| Suite | SLR gain over HMDS | CPA-HS better / equal / worse than HMDS |
|---|---|---|
| Random (150,000) | 4.0% | 62.8% / 32.2% / 5.0% |
| Gaussian elim. (1,000) | 3.4% | 55.1% / 40.9% / 4.0% |
| Gaussian elim. large (108) | 5.6% | 87.0% / 10.2% / 2.8% |
| Epigenomics (1,000) | 3.1% | 62.6% / 31.1% / 6.3% |

On random DAGs, average SLR is 3.53 (CPA-HS) vs 3.68 (HMDS), 3.90 (HEFT), 3.88 (PEFT) and 3.93 (HMDS-Bl): 9.5% below HEFT. CPA-HS is never worse than HMDS-Bl.

Full tables are in `analysis_report.txt`.

## Build and run

```bash
# adjust file names / flags to your layout
g++ -O2 -std=c++17 main_bench.cpp -o bench
./bench
```

## Limitations

Being upfront about what is not yet established:

- CPA-HS uses about 10-60% more wall-clock time than HMDS across the suites. An equal-time comparison (giving HMDS the same time) is planned.
- The baselines do not fully reproduce the pairwise numbers in the HMDS paper (only HMDS vs HMDS-Bl matches closely), so baseline implementations are being audited.
- The Gaussian-elimination-large suite is small (108 instances) and uses a single CCR and heterogeneity setting.
- On the 8-task example, uniform lambda = 6% reaches the same optimum as the ACP-focused stage, so the contribution of ACP focus needs a dedicated ablation.
- CPA-HS is a bounded heuristic, not an exact optimizer.

## Reference

D. Senapati, A. Sarkar, C. Karfa. *HMDS: A Makespan Minimizing DAG Scheduler for Heterogeneous Distributed Systems.* ACM TECS 20(5s), 2021. <https://doi.org/10.1145/3477037>

## Author

Sumit Kumar, Lovepreet Singh Dr. B.R. Ambedkar NIT Jalandhar.
