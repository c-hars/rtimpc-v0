# Benchmark on hard NLPs

### Results

Results using acados (v0.6.2) and IPOPT (3.14.11) are included for reference.

`rtimpc` results are from commit 70ff217 (December 2026).

| Problem | `rtimpc` | acados | IPOPT |
|---|---|---|---|
| Hock-Schittkowski (HS), 116 problems | 99 of 116 | 90 of 116 | 102 of 116 |
| Space Shuttle re-entry, from 5 guesses | 3 of 5 | 0 of 5 | 4 of 5 |
| Double pendulum swing-up, from 6 guesses | 5 of 6 | 3 of 6 | 4 of 6 |
| Tethered kite, maximum pull, from 5 guesses | 1 of 5 | 3 of 5 | 5 of 5 |

> Benchmarking can be rerun, or results reproduced, via:
> - `run_bench`, for rtimpc,
> - `run_bench('', 'ipopt')`, for IPOPT, and
> - `run_bench('', 'acados')` for acados.

### Remarks

These are difficult nonlinear problems, and some have several solutions. The HS problems are from Hock & Schittkowski (1981), "Test examples for nonlinear programming codes".

Each solver is provided with exact derivatives via CasADi, starts from the same guess, and is allowed 200 iterations. The table shows how often each solver converged (and reported converging) to the optimal solution.

### Hock-Schittkowski problems

At a glance, the HS problems that at least one solver misses (✅ optimal, 🟡 converged to another solution, ❌ did not converge):

| Problem | `rtimpc` | acados | IPOPT |
|---|---|---|---|
| HS2 | 🟡 | 🟡 | 🟡 |
| HS13 | ❌ | ❌ | 🟡 |
| HS16 | 🟡 | 🟡 | 🟡 |
| HS20 | 🟡 | 🟡 | 🟡 |
| HS24 | ✅ | ❌ | ✅ |
| HS25 | 🟡 | 🟡 | ✅ |
| HS30 | 🟡 | ✅ | ✅ |
| HS32 | ✅ | ✅ | 🟡 |
| HS44 | ✅ | ❌ | ✅ |
| HS45 | ✅ | 🟡 | ✅ |
| HS47 | 🟡 | 🟡 | 🟡 |
| HS49 | ✅ | ✅ | 🟡 |
| HS54 | ❌ | ❌ | ✅ |
| HS55 | 🟡 | 🟡 | ✅ |
| HS57 | 🟡 | 🟡 | 🟡 |
| HS65 | ✅ | ❌ | ✅ |
| HS68 | ❌ | ❌ | ✅ |
| HS70 | ❌ | ❌ | 🟡 |
| HS74 | ✅ | ❌ | ✅ |
| HS75 | ✅ | ❌ | ✅ |
| HS88 | ✅ | ❌ | ✅ |
| HS89 | ✅ | ❌ | ✅ |
| HS92 | ❌ | ❌ | ✅ |
| HS95 | ✅ | ❌ | 🟡 |
| HS96 | ✅ | ✅ | 🟡 |
| HS97 | ✅ | ✅ | 🟡 |
| HS105 | 🟡 | 🟡 | ✅ |
| HS106 | ❌ | ❌ | ✅ |
| HS108 | ✅ | ✅ | 🟡 |
| HS109 | ❌ | ❌ | ❌ |
| HS114 | ❌ | ❌ | ✅ |
| HS119 | ✅ | ❌ | ✅ |