# Benchmark on hard NLPs

Results using acados and IPOPT are included for reference.

`rtimpc` results are from commit 70ff217 (December 2026), reproducible via `run_bench`.

| Problem | `rtimpc` | acados | IPOPT |
|---|---|---|---|
| Hock-Schittkowski (HS), 116 problems | 99 of 116 | 90 of 116 | 102 of 116 |
| Space Shuttle re-entry, from 5 guesses | 3 of 5 | 0 of 5 | 4 of 5 |
| Double pendulum swing-up, from 6 guesses | 5 of 6 | 3 of 6 | 4 of 6 |
| Tethered kite, maximum pull, from 5 guesses | 1 of 5 | 3 of 5 | 5 of 5 |

These are difficult nonlinear problems, and some have several solutions. The HS problems are from Hock & Schittkowski (1981), "Test examples for nonlinear programming codes".

Each solver starts from the same guess and is allowed 200 iterations. The table shows how often it converged to the best known solution.