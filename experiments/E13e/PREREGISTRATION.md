# E13e pre-registration — admit a shell only where the front has arrived, and make the verdict independent of the margin

E13d's FAIL had one shell behind it: C4's minus side `d = 11`, reading `4.7e-7`. It passed the stationarity
test for a mechanical reason — **a shell whose whole value is below `SETTLE` cannot move by more than
`SETTLE`**, so "it stopped" is vacuously true for it. The rule admitted a shell the front had not reached.

The fix cannot be another number picked by eye. It is a different observable: the front's **arrival time**,
which this repo already defines and already uses everywhere — `epsilon_onset = 1e-6`, recorded at the end of
a substep. This file freezes that condition, and puts the new weight on two `ρ` values that have never been
run (`0.05` and `0.90`, i.e. just above the suppressed limit and just below the unsuppressed one).

## 0. Disclosure — this is the third narrowing, and it is on the record

Both restrictions are post hoc and neither is disguised:

* `d ≥ 2`: written after E13c's `4.3e-5` at C2's `d = 1` was seen (E13d).
* "arrived": written after E13d's `4.7e-7` at C4's `d = 11` was seen (here).

Together they exclude exactly the two shells that failed those two runs. That is what a conditional claim
costs, and it is stated here rather than hidden: **the unconditional statement was falsified twice and stays
falsified; what survives is "where the front has arrived, and at `d ≥ 2`, the ceiling is `1 − λ/(w·S)`".**
E13d's four cells are also already seen, so they carry no blind weight here; only C8 (`ρ = 0.05`) and
C9 (`ρ = 0.90`) do.

## 1. Arrival, measured by the repo's own threshold

For a shell, the **arrival bucket** is the first bucket `b ∈ 1..T_end` whose shell maximum exceeds
`epsilon_onset = 1e-6` (the `PARAMS` onset threshold already used by E03d/E03e). It is read off the same
bucket-end snapshots as the peaks; `None` if the shell never crossses it.

Admission for the claim (**all three**, frozen):

1. `d ≥ 2` (E13d's domain, unchanged);
2. the shell has an arrival bucket, and `arrival ≤ T_end − K`, `K_ref = 4`;
3. `|peak_F − peak_T| ≤ SETTLE = TOL = 1e-6` (E13c's bar, unchanged).

Condition 2 is a statement about the front's motion, not about the ceiling: it says the front was already
there four buckets before the end, so the shell had time to saturate *if it was going to*. The snapshot
arrival is an upper bound on the substep onset, so this condition errs on the strict side.

**K-invariance.** The same claim is recomputed for `K ∈ {2, 3, 4, 5, 6}`. The verdict's content — "every
judged shell matches `x*`" — must hold at **every** `K` in that set; if it holds at some `K` and not at
another, the verdict is INCONCLUSIVE, because then the answer is a property of the margin rather than of the
ceiling. The non-vacuity counts are evaluated once, at `K_ref = 4` (they are bookkeeping, not content).

## 2. Cells and ceilings (frozen, computed from `1 − λ/(w·S)` alone)

| cell | ρ | λ | m | S | x* | status |
|---|---|---|---|---|---|---|
| C1 | 0.35 | 0.05 | 64 | 7.05 | 0.992119779354 | reference (E13/E13c/E13d ran it) |
| C2 | 0.00 | 0.05 | 64 | 6.00 | 0.990740740741 | reference; `-` side structurally zero |
| C4 | 0.15 | 0.05 | 64 | 6.45 | 0.991386735573 | seen in E13d |
| C5 | 0.60 | 0.05 | 64 | 7.80 | 0.992877492877 | seen in E13d |
| C6 | 0.35 | 0.02 | 64 | 7.05 | 0.996847911742 | seen in E13d |
| C7 | 0.35 | 0.15 | 64 | 7.05 | 0.976359338061 | seen in E13d |
| C7p | 0.35 | 0.15 | 256 | 7.05 | 0.976359338061 | seen in E13d; grid rung |
| C8 | 0.05 | 0.05 | 64 | 6.15 | 0.990966576332 | **blind** |
| C9 | 0.90 | 0.05 | 64 | 8.70 | 0.993614303959 | **blind** |

`T = 12`, `T_end = 14`, `D_MAX = 11`, `TOL = 1e-6`, `SETTLE = 1e-6`, all unchanged.

## 3. Claims (frozen)

* **C1_arrived_ceiling** — every admitted shell, all nine cells, both sides, matches `x*` within `1e-6`;
  and the match holds for every `K ∈ {2,3,4,5,6}` at `K_ref`'s admission otherwise being fixed. PASS also
  requires non-vacuity at `K_ref`: **at least 12 admitted in total**, **at least 2 on the `+` side of each
  of C4, C5, C6, C7, C8, C9**, and **at least 4 pooled on the `-` side of those six cells**.
* **S1_zero** — C2's `-` side is still exactly zero at `T_end`; a reproduction, not a blind test.
* **S2_grid** — C7p (`m = 256`, `λ = 0.15`) admits at least 3 shells on the `+` side and every one matches.

Verdict: PASS only if all three pass **and** the `K`-invariance holds. INCONCLUSIVE if every judged shell
matches but the counts fall short or the `K`-invariance fails. A mismatch on an admitted shell is FAIL /
`conjecture_wrong`; a failed instrument control is `tool_wrong` and voids the reading.

**A PASS here is a conditional statement**: arrived shells, `d ≥ 2`, `λ ∈ [0.02, 0.15]`, `ρ ∈ [0, 0.90]`.
It is not a repaired version of E13's unconditional claim, and it does not repair E13's or E13c's FAILs.

## 4. Controls (frozen)

1. **E13 reproduction** — `peak_F` equals E13's stored peak to `1e-12` for C1 and C2.
2. **Arrival actually bites** — at least one shell that passes condition 3 (stationarity and `d ≥ 2`) is
   excluded by condition 2 at `K_ref`; otherwise the new condition is doing nothing and the protocol is
   E13d again.
3. **Cone-only formula** — `S = 3` gives `0.981481481`, which must miss each of the six blind cells by
   `> 1e-3`.
4. **Distinct cells do not share a ceiling** — every pair with distinct `(ρ, λ)` differs in `x*` by
   `> 1e-4`; C7/C7p share theirs by design.
5. **Arrival is not vacuous** — at least 3 of the six blind cells admit at least 2 shells on the `+` side at
   `K_ref`, i.e. the front reaches enough shells for the claim to have volume.
6. **`K`-invariance is checked, not assumed** — the per-`K` verdict is computed and stored; a `K`-dependent
   answer is INCONCLUSIVE (enforced in the tests, not just reported).

## 5. What still falsifies this

Any admitted shell at any `K` in the set missing `x*` by more than `1e-6` → FAIL / `conjecture_wrong`, with
no further narrowing afterwards. If C8 (`ρ = 0.05`, where the suppressed column barely drives anything) or
C9 (`ρ = 0.90`, where it barely suppresses) misses, that is a fact about the formula and will be recorded as
one.

## 6. Relation to the earlier receipts

`de7707b4` (E13) FAIL, `483afd84` (E13b) INCONCLUSIVE, `65767317` (E13c) FAIL, `eb2fe1b6` (E13d) FAIL — all
stand. E13e is a fifth, conditional protocol and its receipt will say which condition it rests on.

## 7. Stop conditions

Same as E13d: a cell with no peak history → QUARANTINED; an instrument control failing → `tool_wrong`,
readings void; runtime over 20 minutes → QUARANTINED, do not shrink cells, `T_end` or `K`; any post-run
change to the cells, the domain, the arrival definition, `K`, `SETTLE` or a prediction → void, re-freeze,
re-issue.
