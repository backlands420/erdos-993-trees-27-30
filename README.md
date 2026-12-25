# Erdős #993: independence sequences of ALL trees on 27–30 vertices

Status: READY (24/12/2026). Two independent programs agree at n = 27; blind review OK.

| n | trees (A000055) | non-unimodal | non-log-concave |
|---|---|---|---|
| 26 | 279,793,450 | 0 | 2 (reproduces Kadrawi–Levit–Yosef–Mizrachi) |
| 27 | 751,065,460 | 0 | 0 |
| 28 | 2,023,443,032 | 0 | 19 |
| 29 | 5,469,566,585 | 0 | 7 |
| 30 | 14,830,871,802 | 0 | 121 |

So every tree on at most 30 vertices has a unimodal independence sequence (previously published exhaustive range: n ≤ 26),
and the smallest odd-order non-log-concave tree has 29 vertices. Every listed tree fails log-concavity only at k = α−1.

- Program A (code/a993.cpp): centroid decomposition, exhaustive; counts match A000055 for all n.
- Program B (code/b993.c, nauty gentreeg (Li–Ruskey) + plain tree DP, run with code/runB.sh in 4 res/mod parts): identical tree count, non-unimodal/non-LC counts, order-independent polynomial hash sum (e548ce6a2ae58f46), sum of I(T;1) and alpha histogram with A for every n ≤ 24 and for n = 27 (logs/b_27_combined.out). n = 28–30 rest on program A (verified logic, brute-force agreement n ≤ 18) plus per-tree certificates.
- cert993.py: each listed non-log-concave tree re-verified (tree, polynomial by a different recursion, non-LC, unimodal, pairwise non-isomorphic): logs/cert*.txt.
- Blind review (Claude): no defects; own brute force (2^n subsets) agrees with A on everything for n ≤ 18.
- Context: a provisional preprint (arXiv 2610.07943, not peer reviewed) claims a full proof of unimodality for forests; this is an independent computational check.

Files: `code/` (programs A and B, `runB.sh`, `cert993.py`), `logs/` (program A for n = 27..30, program B combined for n = 27, certificate runs), `data/nonlc_n.txt` (every non-log-concave tree, parent array and polynomial). The program B logs for n ≤ 24 and the blind reviewer's brute-force files are not included in this repository.

AI: Claude Opus (Anthropic, via Claude Code) wrote and ran both programs; a separate Claude instance reviewed blind. No human referee.

## Second session (independent recheck, 25 Dec 2026)

A separate session, on another machine, ran `code/cert993.py` on `data/nonlc_26/28/29/30.txt`: 2, 19, 7 and 121 trees, all pairwise non-isomorphic, 0 failures. It checked that the tree counts in `logs/a_27..30.out` equal A000055(27..30), that each alpha histogram sums to the tree count, that the number of lines in each `data/nonlc_n.txt` equals the logged non-log-concave count, and that program A and program B agree at n = 27 on the hash sum, the sum of I(T;1) and the full alpha histogram. It did not rerun programs A or B.
