# Benchmark on hard NLPs

Results using acados and IPOPT are included for reference.

`rtimpc` results are from commit 4789e0e (December 2026), reproducible via `run_bench`.

| Problem | `rtimpc` | acados | IPOPT |
|---|---|---|---|
| HS10 | ✓ (14) | ✓ (16) | ✓ (12) |
| HS13 | ✗ | ✗ | ✗ |
| HS15 | ✓ (5) | ✓ (190) | ✓ (21) |
| HS29 | ✓ (11) | ✓ (113) | ✓ (8) |
| HS39 | ✓ (19) | ✓ (20) | ✓ (23) |
| HS40 | ✓ (4) | ✓ (4) | ✓ (18) |
| HS43 | ✓ (7) | ✓ (7) | ✓ (9) |
| HS71 | ✓ (7) | ✓ (7) | ✓ (20) |
| HS107 | ✓ (5) | ✓ (5) | ✓ (28) |
| HS113 | ✓ (5) | ✓ (9) | ✓ (11) |
| Space Shuttle re-entry, from 5 guesses | 3 of 5 | 0 of 5 | 4 of 5 |
| Double pendulum swing-up, from 6 guesses | 5 of 6 | 3 of 6 | 5 of 6 |
| Tethered kite, maximum pull, from 5 guesses | 0 of 5 | 0 of 5 | 5 of 5 |

These are difficult nonlinear problems, and some have several solutions. The HS problems are from Hock & Schittkowski (1981), "Test examples for nonlinear programming codes".

Each solver starts from the same guess and is allowed 200 iterations. A ✓ means that it converged to the best known solution, with the number of iterations in brackets. Note: an IPOPT iteration does less work than an iteration of `rtimpc` or acados.