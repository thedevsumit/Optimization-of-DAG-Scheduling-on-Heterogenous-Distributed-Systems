# CPA-HS: Critical-Path-Aware Hybrid Scheduler for DAGs on Heterogeneous Systems

CPA-HS is a deterministic, bounded-search static scheduler that maps a task DAG onto fully connected heterogeneous processors to minimize makespan. It extends the depth-first branch-and-bound (DFBB) framework of **HMDS** (Senapati, Sarkar, Karfa, ACM TECS 2021) with:

1. **Admissible lower bound kept intact (theoretical correctness fix).** HMDS rescales its predicted-finish-time (PFT) table to repair rank order, which breaks its own lower-bound proof. CPA-HS keeps the unscaled table (`PFT_u`) for pruning and repairs only the scalar priority keys; empirically this is a zero-cost admissibility fix (~0.00%–0.01% average SLR impact), not a primary driver of makespan reduction.
2. **Idle-slot insertion.** Tasks can be placed into idle gaps on a processor instead of only appended at the end.
3. **Multi-order seed portfolio.** Five greedy schedules (three task orderings, with and without insertion) give a strong starting incumbent. Seed 5 reproduces HMDS-Bl up to tie-breaking whenever `capT >= 5` (smaller budgets skip Seed 5 because Seeds 1–4 consume `4|V|` nodes), so CPA-HS empirically matches or beats HMDS-Bl at standard budgets.
4. **Three-stage, critical-path-guided DFBB** under a fixed cumulative node budget `capT * |V|`:
   - Stage 1: ACP widening (`ops+1`, `1.5 * lambda` on the dynamically traced actual critical path) plus non-ACP tail pruning (`idx >= floor(2|V|/3)`)
   - Stage 2: uniform search with tolerance `lambda + 1%`
   - Stage 3: secondary task order

> Status: **complete research manuscript**, not yet peer reviewed. See [Limitations](#limitations).

## Paper

LaTeX source: `main_final.tex` (IEEEtran two-column format).

Contains the complete deterministic specification, Lemma 1 admissibility proof with a constructive HMDS inadmissibility counterexample, asymptotic complexity upper bounds, 3-processor 8-task walkthrough (HEFT 54, PEFT/HMDS 59, uncapped HMDS 48, CPA-HS 40 = exact global optimum verified over all 61 topological orders x 3^8 mappings), full 152,108-DAG benchmark evaluation, single-platform equal-wall-clock-time fairness analysis across all seven budgets (`2^1..2^12`), baseline reproducibility audit, and exact-seed 15-variant 4,000-DAG component ablation.

## Algorithms implemented

| Algorithm | File |
|---|---|
| HEFT, PEFT, PALG (1-step lookahead variant), PPTS, PSLS | baseline `.cpp` files |
| HMDS-Bl (baseline) / HMDS (DFBB) | `hmds_bl.cpp`, `hmds.cpp` |
| **CPA-HS (proposed)** | `cpa_hs.cpp` |
| Shared DAG, cost model, helpers | `common.hpp` |
| Benchmark driver (Suites + Exp 4–6 + Equal-Time) | `main_bench.cpp` |
| Exact-seed 15-variant component ablation | `ablation.cpp` |

## Experimental setup & testbed

Mirrors the HMDS paper where possible (`ops = 2`, `lambda = 5%`, `capT = 1024`, node budget `capT * |V|`, `delta = 0.1`, `seed = 2021106`).

- **Timing testbed:** 13th Gen Intel Core i5-13420H, 16 GiB RAM, Fedora Linux 44 (kernel `7.2.9-201.fc44.x86_64`), GCC 16.2.1 (`-O3 -std=c++17`), single-threaded (`--threads 1`), `std::chrono::steady_clock` (nanosecond resolution).

| Suite | Instances |
|---|---|
| Random DAGs (`|V| = 10..50`, varied `alpha`, `CCR`, `beta`, `|P|`) | 150,000 |
| Gaussian elimination | 1,000 |
| Gaussian elimination, large (`|V|` up to 209, `|P| = 4, 8`) | 108 |
| Epigenomics | 1,000 |

## Results (summary)

| Suite | SLR gain over HMDS | CPA-HS better / equal / worse than HMDS | Single-Threaded Runtime (HMDS vs. CPA-HS, i5-13420H) |
|---|---|---|---|
| Random (150,000) | 4.01% | 62.8% / 32.2% / 5.0% | 3.00 ms vs. 3.35 ms |
| Gaussian elim. (1,000) | 3.35% | 55.1% / 40.9% / 4.0% | 1.59 ms vs. 2.26 ms |
| Gaussian elim. large (108) | 5.63% | 87.0% / 10.2% / 2.8% | 5.27 ms vs. 9.63 ms |
| Epigenomics (1,000) | 3.06% | 62.6% / 31.1% / 6.3% | 1.32 ms vs. 2.14 ms |

On random DAGs, average SLR is **3.5325** (CPA-HS) vs. 3.6578 (PSLS), 3.6799 (HMDS), 3.8779 (PEFT), 3.8846 (PALG), 3.9031 (HEFT), 3.9230 (PPTS), and 3.9268 (HMDS-Bl, 0.0% worse).

**Held-out seed validation (`--seed 12345`, 3,108 DAGs, `--threads 1`):** CPA-HS again ranks #1 across all eight schedulers with 0.0% HMDS-Bl regressions, reducing average SLR below HMDS by 3.75% on Random (`n=1,000`, 63.2/32.3/4.5%), 3.50% on GE (`n=1,000`, 56.4/40.1/3.5%), 5.30% on GE-Large (`n=108`, 82.4/16.7/0.9%), and 3.98% on Epigenomics (`n=1,000`, 64.1/29.5/6.4%; all `p <= 1.5e-25`).

### Equal wall-clock deadline fairness — time-capped HMDS (`lambda = 5%`, `|P|=4, CCR=0.5, beta=0.75`, i5-13420H, `--threads 1`)

Uncapped HMDS is given a wall-clock deadline equal to CPA-HS's measured runtime on each graph (i.e., HMDS receives *at most* CPA-HS's time and stops early whenever its pruned search tree finishes).

- **Gaussian Elimination (`experiments_report_ge.txt`, n=500):** CPA-HS achieves lower mean SLR at all 7 budgets (`2^1..2^12`), winning **55.4% / 37.0% / 7.6%** at `capT = 2^4` and **57.0% / 41.8% / 1.2%** at `capT = 2^10` (0.944 ms vs. 0.647 ms; HMDS exhausts its pruned tree before the deadline on 74.2% of graphs). At `2^1` and `2^2`, losses are 32.0% and 25.6%, and skipping Seed 5 causes 11.8% / 2.0% regressions vs. HMDS-Bl.
- **Epigenomics (`experiments_report_epi.txt`, n=500, fixed `|P|=4, CCR=0.5, beta=0.75`):** CPA-HS achieves lower mean SLR at all 7 budgets, with losses dropping from 40.6% (`2^1`) and 22.8% (`2^4`) to 6.6% (`2^8`), **93.4% / 5.2% / 1.4%** at `capT = 2^10` (1.515 ms vs. 0.758 ms; 84.8% HMDS exhaustion), and **93.6% / 5.4% / 1.0%** at `2^12`. *(Across the full 1,000-graph Epigenomics parameter grid, CPA-HS vs. HMDS is 62.6% / 31.1% / 6.3%.)*

### Exact-seed 15-variant component ablation (4,000 DAGs)

- **Approximate ~4% Random-DAG gain decomposition over HMDS:** idle-slot insertion alone (`HMDS + Insertion`) contributes **+2.10%** (~half of the total gain), multi-order seeding + secondary order adds **~0.7–0.8%**, and Stage-1 ACP widening + multi-stage search adds **~1.1%** (while unscaled `PFT_u` alone is `0.00%`, serving as a formal admissibility fix).

- **Multi-order seeding + secondary order (`Full 3-Stage` vs. `Single-Order O_h`):** 34.9/52.0/13.1% Random (`p=1.2e-46`), 19.5/72.6/7.9% GE (`p=1.7e-12`), 32.1/53.8/14.1% Epigenomics (`p=3.3e-17`).
- **ACP widening alone (`3-Stg ACP widen only` vs. `3-Stg no ACP/no tail`):** 17.5/74.9/7.6% Random, 19.5/75.4/5.1% GE, 22.8/70.6/6.6% Epigenomics (all `p <= 5.1e-19`).
- **Non-ACP tail pruning on top of ACP (`Full 3-Stage` vs. `3-Stg ACP widen only`):** 16.7/73.2/10.1% Random (`p=9.7e-9`), 10.4/81.7/7.9% GE (`p=0.076`), 7.1/83.3/9.6% Epigenomics (`p=0.063`), reducing mean expanded nodes on all three suites.

## Build and run

```bash
# Main benchmark & Experiments 4-6 (use --threads 1 on Linux for clean equal-time runs)
g++ -O3 -std=c++17 -fopenmp main_bench.cpp heft.cpp peft.cpp palg.cpp ppts.cpp psls.cpp hmds_bl.cpp hmds.cpp cpa_hs.cpp -o hmds_bench
./hmds_bench --suite all
./hmds_bench --exp all --exp-graph ge --threads 1 --exp-csv experiments_ge.csv --exp-report experiments_report_ge.txt
./hmds_bench --exp 6 --exp-graph epi --threads 1 --exp-csv experiments_epi.csv --exp-report experiments_report_epi.txt

# Exact-seed 15-variant component ablation
g++ -O3 -std=c++17 -fopenmp ablation.cpp hmds.cpp hmds_bl.cpp -o ablation
./ablation ge_epi
./ablation random 2000
```

## Engineering & Measurement Notes (Changelog)

- **Coarse-clock equal-time & ASD bug fix:** Earlier Windows/MinGW runs (`experiments_report_ge.txt` v1) suffered from coarse timer ticks rounding sub-millisecond runs to `0 us` (causing `HMDS_Bl` ASD blowups in Exp 5b and disabling `HMDS_tm`'s deadline when `deadline_us == 0` in `hmds.cpp`, artificially producing 54.2% / 47.0% losses at `capT = 2^1, 2^2`). This was fixed by using `deadline_us = -1.0` as the uncapped sentinel, polling every 8 nodes for deadlines `< 500 us`, averaging `HMDS_Bl` over `K = 32` repetitions in `exp_run`, and running all timing benchmarks on native Linux (`CLOCK_MONOTONIC`).
- **Sign-test underflow fix:** Replaced naive `exp(lp)` summation with log-sum-exp formatting (`format_sign_test_p`) so large-sample `p`-values never underflow to `0.00e+000`.
- **Defensive edge-case guards:** Added `key > 1e-12` guards before MSR division in `cpa_hs.cpp` and `hmds.cpp`, and `!onAcp` visited checks in `updateAcp` as defensive safeguards for general DAG inputs containing zero-WCET dummy tasks (not triggered by our benchmark generators, which clamp all WCETs to `>= 1.0`).

## Limitations

- At ultra-small budgets (`capT <= 4`), Phase-1 overhead narrows equal-time margins and Seed 5 (HMDS-Bl) is skipped by the budget check; use `capT >= 16` to avoid HMDS-Bl regressions and `capT >= 64..1024` for consistently low equal-time loss rates across both workflows.
- Baseline pairwise counts against HEFT/PEFT/PALG/PPTS/PSLS differ from Table 2 of Senapati et al. (2021) due to insertion-vs.-append asymmetry (list baselines use idle-slot insertion whereas HMDS-Bl/HMDS use append-only per HMDS Eq. 3), unspecified random-DAG edge density (`p_adj = 0.25, p_skip = 0.08`), and `palg.cpp` implementing a one-step child-EFT lookahead variant. Only the internal HMDS vs. HMDS-Bl comparison matches Table 2 closely (79.6/20.4/0.0% vs. 77.6/22.4/0.0%).
- Equal-time sweeps cover Gaussian Elimination and Epigenomics across all 7 budgets (`2^1..2^12`), while Random DAGs were evaluated at equal node budget.
- The Gaussian-elimination-large suite is modest (108 instances at a single CCR and heterogeneity setting).
- CPA-HS is a bounded heuristic, not an exact optimizer, and `UpdateACP` traces a single tight critical chain.

## Reference

D. Senapati, A. Sarkar, C. Karfa. *HMDS: A Makespan Minimizing DAG Scheduler for Heterogeneous Distributed Systems.* ACM TECS 20(5s), 2021. <https://doi.org/10.1145/3477037>

## Authors

Sumit Kumar, Lovepreet Singh — Department of Computer Science and Engineering, Dr. B.R. Ambedkar NIT Jalandhar.
