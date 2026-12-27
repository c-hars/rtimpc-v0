# Benchmark on hard NLPs

### Results

Results using acados (v0.6.2), IPOPT (3.14.11) and MATLAB's `fmincon` are included for reference.

| Problem | `rtimpc` | acados | IPOPT | `fmincon` |
|---|---|---|---|---|
| Hock-Schittkowski (HS) | 100 of 116 | 91 of 116 | 106 of 116 | 101 of 116 |
| lit02 (space shuttle) | 1 of 5 | 0 of 5 | 4 of 5 | 0 of 5 |
| dompc02 (double pendulum) | 5 of 6 | 3 of 6 | 4 of 6 | 4 of 6 |
| dompc03 (tethered kite) | 0 of 5 | 3 of 5 | 5 of 5 | 1 of 5 |
| grampc03 (two robot arms) | 5 of 5 | 3 of 5 | 5 of 5 | 4 of 5 |
| lit05 (hang glider) | 3 of 5 | 2 of 5 | 4 of 5 | 2 of 5 |
| lit06 (goddard rocket) | 4 of 5 | 0 of 5 | 5 of 5 | 0 of 5 |
| lit11 (supersonic climb) | 5 of 5 | – | 5 of 5 | 5 of 5 |
| lit12 (mars landing) | 0 of 5 | 0 of 5 | 4 of 5 | 5 of 5 |
| matlab02 (truck and trailer) | 4 of 5 | 3 of 5 | 4 of 5 | 5 of 5 |
| mpctools01 (ball maze) | 3 of 5 | 3 of 5 | 1 of 5 | 3 of 5 |

> Benchmarking can be rerun, or results reproduced, via:
> - `run_bench`, for rtimpc,
> - `run_bench('', 'ipopt')`, for IPOPT,
> - `run_bench('', 'acados')`, for acados, and
> - `run_bench('', 'fmincon')`, for fmincon.

### Remarks

These are difficult nonlinear problems, and some have several solutions. The HS problems are from Hock & Schittkowski (1981), "Test examples for nonlinear programming codes".

Each solver is provided with exact derivatives via CasADi (3.6.7), starts from the same guess, and is allowed 200 iterations. The table shows how often each solver converged (and reported converging) to the optimal solution.

All four solver's settings are largely kept to their defaults.

> The exceptions are a) `rtimpc`'s Hessian approximation (exact or Gauss-Newton) and b) `rtimpc`'s regularisation options. Both are set per-problem (`'mirror'`, `'project'`, `'none'`). The other solvers follow:
> - acados, the solver whose machinery is closest to `rtimpc`, uses the same Hessian option and the same regularisation, except `PROJECT` whenever `rtimpc` has `'none'`
>    - This was decided as fairest, despite seemingly breaking parity. Even with `'none'`, `rtimpc` always has some regularisation active due to its inertia correction, which convexifies the QP when needed. acados has no direct equivalent for this config, and without any regularisation its QPs generally fail at a higher rate (than would be fair to compare against).
> - IPOPT and `fmincon` both use Casadi's exact Hessian throughout, along their default approach to regularisation (inertia correction for IPOPT, a trust-region step for fmincon).

#### Appendix: Hock-Schittkowski problems

| Result | `rtimpc` | acados | IPOPT | `fmincon` |
|---|---|---|---|---|
| ✅ converged, optimal | 100 | 91 | 106 | 101 |
| 🟡 converged, suboptimal | 8 | 8 | 10 | 12 |
| 🟠 did not converge, optimal | 3 | 7 | 0 | 0 |
| ❌ did not converge | 5 | 10 | 0 | 3 |

At a glance, the HS problems that at least one solver misses:

| Problem | `rtimpc` | acados | IPOPT | `fmincon` |
|---|---|---|---|---|
| HS2 | 🟡 | 🟡 | 🟡 | 🟡 |
| HS13 | 🟠 | ❌ | 🟡 | ✅ |
| HS16 | 🟡 | 🟡 | 🟡 | 🟡 |
| HS20 | 🟡 | 🟡 | 🟡 | 🟡 |
| HS24 | ✅ | 🟠 | ✅ | ✅ |
| HS25 | 🟡 | 🟡 | ✅ | ✅ |
| HS44 | ✅ | 🟠 | ✅ | ✅ |
| HS47 | 🟡 | 🟡 | 🟡 | 🟡 |
| HS54 | ❌ | ❌ | ✅ | ✅ |
| HS55 | 🟡 | 🟡 | 🟡 | ✅ |
| HS57 | 🟡 | 🟡 | 🟡 | 🟡 |
| HS59 | ✅ | ✅ | ✅ | 🟡 |
| HS65 | ✅ | ❌ | ✅ | ✅ |
| HS68 | 🟠 | 🟠 | ✅ | ✅ |
| HS70 | ❌ | ❌ | 🟡 | 🟡 |
| HS74 | ✅ | ❌ | ✅ | ✅ |
| HS75 | ✅ | ❌ | ✅ | ✅ |
| HS88 | ✅ | 🟠 | ✅ | ✅ |
| HS89 | ✅ | 🟠 | ✅ | ✅ |
| HS92 | ❌ | ❌ | ✅ | ✅ |
| HS95 | ✅ | 🟠 | ✅ | 🟡 |
| HS96 | ✅ | ✅ | ✅ | 🟡 |
| HS97 | ✅ | ✅ | 🟡 | 🟡 |
| HS98 | ✅ | ✅ | ✅ | 🟡 |
| HS101 | ✅ | ✅ | ✅ | ❌ |
| HS102 | ✅ | ✅ | ✅ | ❌ |
| HS105 | 🟡 | 🟡 | ✅ | ✅ |
| HS106 | ❌ | ❌ | ✅ | ✅ |
| HS108 | ✅ | ✅ | 🟡 | 🟡 |
| HS109 | ❌ | ❌ | ✅ | ❌ |
| HS114 | 🟠 | 🟠 | ✅ | ✅ |
| HS119 | ✅ | ❌ | ✅ | ✅ |
