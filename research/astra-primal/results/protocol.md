Frozen before generation and evaluation of fresh ordinary suite, 2026-12-20 UTC.
Primary comparisons, no post-blind implementation/parameter selection:
- direct prefix engine (fit=4, 6 completed continuations max, eta=1) after M04 warm 3.05 s vs M04 full 4.14 s.
- arbitrary rank exposure dual-v1 (blocks=0 patches=0, prepare safeguards, train=.45 s) after M04 warm 3.05 s vs same full M04.
- paired arc boundary macro v1 (.85 s dev probe only; formal uses available budget), after M04 warm 3.05 s vs same full M04.
All ordinary comparisons use exactly the same 25 fresh V3 cases; distinct new stress cases and historical S03 reported separately.
Two rounds, 15076213 and 21845899; same seed within each pair, AB/BA reversed. Seed and order effects are not independently identified across rounds.
Pin one job per chosen core, each pair sequential, fixed four workers, two-stage pipeline clock starts before M04 and includes phases; explicit hard external wall 4.30 s, 268435456 B RLIMIT_AS, failures zero. Candidate is single-thread per process and phases are sequential. Official local scorer (same bytes as archived S03) is outside solve wall.
Frozen source and executable hashes are recorded. V11 full solver not present in handoff; M04 from repo main commit 52f885044bb27829b851052b09c2416a88a349aa is the control. No generated feasibility witness used by any timed solver.
