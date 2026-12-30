# E13d pre-registration — the closed form on its own domain, tested where no ceiling is known yet

E13c came back **FAIL** on 29 judged shells: 28 land on `1 − λ/(w·S)` to `2e-9`, and the 29th — C2's
`d = 1`, the shell next to the source — misses by `4.3e-5`. The diagnosis (the derivation assumes all nine
in-neighbours sit at the same saturated value, and at `d = 1` one of the three groups is the pinned source)
was written *after* that number was seen, so it does not count as anything until it is frozen into a
protocol. This file freezes it, and puts the weight of the test where nothing is known yet: four cells with
`ρ` and `λ` values this protocol has never run.

## 0. Disclosure

E13's and E13c's full per-shell tables are known before this file was frozen, including C2 `d = 1`
(`0.9907839...`, missing the closed form by `4.3e-5`). The restriction to `d ≥ 2` is therefore **post hoc**
and is declared as such: it narrows the claim, it does not correct it, and E13's `de7707b4` and E13c's
`65767317` remain FAIL on the record.

What is blind here is not the restriction but the cells: `ρ = 0.15`, `ρ = 0.60`, `λ = 0.02`, `λ = 0.15`
have never been run under this protocol, and the ceilings this file predicts for them are computed from
`1 − λ/(w·S)` alone. The `d = 1` readings at those cells are recorded and printed (control 5) but not
judged — the restriction is made visible rather than quiet.

## 1. Why `d = 1` is outside the premise — structural, not empirical

A node's in-neighbourhood on the layered lattice is the `3 × 3` block one bucket back: three nodes at shell
`d − 1`, three at shell `d`, three at shell `d + 1`. `S = 6 + 3ρ` assumes **all nine sit at the same
saturated value** `x*` (weights `1`, `1`, `ρ`).

* At `d = 1` the `d − 1` group is the source plane, whose value is set by whatever pins the source, not by
  this fixed point. That group carries weight `1` and does not vanish at any `ρ`.
* At `d = 1` the `d + 1` group is the front that has not arrived. At `ρ = 0` its weight is `0` and it drops
  out; at `ρ > 0` it contributes nothing instead of `ρ·x*`.
* At `d ≥ 2` all three groups are shells that have saturated to the same `x*`. The residual on shell 1
  propagates into shell 2 attenuated: E13c measured `2.0e-7` at C2 `d = 2` against `4.3e-5` at `d = 1`,
  an order of magnitude down and inside the claim tolerance.

So the domain of the closed form is `d ≥ 2`, and the claim below is stated on that domain only.

## 2. Protocol — E13c's, unchanged except the cells

* `T = 12`, `T_end = 14`; `peak_T` = max over buckets 1..12, `peak_F` = max over 1..14; judged quantity
  `peak_F`. A shell is admitted iff `peak_F > 0` and `|peak_F − peak_T| ≤ SETTLE`.
* `SETTLE = TOL = 1e-6`, still derived from the claim (a shell that can still move by more than the claim's
  tolerance cannot tell `x*` from `x* ± TOL`), not picked.
* Claim tolerance `|peak_F − x*| ≤ 1e-6`, on admitted shells with `d ≥ 2`.
* `D_MAX = 11`; everything the lattice allows is recorded, admission decides what is judged.

| cell | ρ | λ | m | S = 6+3ρ | x* = 1 − λ/(w·S) | status |
|---|---|---|---|---|---|---|
| C1 | 0.35 | 0.05 | 64 | 7.05 | 0.992119779354 | reference (E13c ran it) |
| C2 | 0.00 | 0.05 | 64 | 6.00 | 0.990740740741 | reference (E13c ran it; `-` side is structurally zero) |
| C4 | 0.15 | 0.05 | 64 | 6.45 | 0.991386735573 | **blind** |
| C5 | 0.60 | 0.05 | 64 | 7.80 | 0.992877492877 | **blind** |
| C6 | 0.35 | 0.02 | 64 | 7.05 | 0.996847911742 | **blind** |
| C7 | 0.35 | 0.15 | 64 | 7.05 | 0.976359338061 | **blind** |
| C7p | 0.35 | 0.15 | 256 | 7.05 | 0.976359338061 | **blind**, grid rung |

## 3. Claims (frozen)

* **C1_domain_ceiling** — every admitted shell with `d ≥ 2`, in every cell, both sides, matches `x*`
  within `1e-6`. PASS additionally requires non-vacuity: **at least 10 admitted in domain in total**,
  **at least 2 on the `+` side of each of C4, C5, C6, C7**, and **at least 3 pooled on the `-` side of
  C4..C7** (pooled because the crawl rate on the `-` side depends on `ρ`, and demanding a per-cell count
  there would be a threshold chosen by the same species of guess E13b died of).
* **S1_zero** — C2's `-` side is still exactly zero at `T_end = 14`. This is a reproduction of E13c's
  structural zero, not a blind test; it is kept because a protocol that stops checking it stops knowing it.
* **S2_grid** — C7p (`m = 256`) admits at least 3 shells on the `+` side and every one matches. This asks
  whether the ceiling at a `λ` never run at `m = 256` is grid-independent, which E13c could not ask
  (it only had `λ = 0.05`).

Verdict: PASS only if all three pass. INCONCLUSIVE if every judged shell matches but the non-vacuity
counts fall short — the counts are frozen here, so a narrower domain cannot buy a cheap PASS. A mismatch on
an admitted in-domain shell is FAIL / `conjecture_wrong`; a failed instrument control is `tool_wrong` and
voids the reading.

**A PASS here is a statement about `d ≥ 2` and about `λ ∈ [0.02, 0.15]`, `ρ ∈ [0, 0.60]`.** It says
nothing about `d = 1`, nothing about `λ` outside that range, nothing about the front's speed, and it does
not turn E13's or E13c's FAIL into a pass.

## 4. Controls (frozen)

1. **E13 reproduction** — `peak_F` equals E13's stored peak to `1e-12` for C1 and C2, the two cells E13 ran.
2. **Admission is not free** — at least one shell rejected overall, and at least one on C1's `-` side.
3. **Cone-only formula** — `S = 3` gives `0.981481481`, which must miss each of C4..C7 by `> 1e-3`.
4. **No two cells with distinct `(ρ, λ)` share a ceiling** — every such pair differs in `x*` by `> 1e-4`,
   so a single number cannot cover the set and the `ρ`- and `λ`-dependence is actually being asked about.
   C7 and C7p are the same `(ρ, λ)` at two rungs and share their ceiling **by design**; they are excluded
   from this comparison. (Amended before the first receipt — see §4a.)
5. **`d = 1` is live, not empty** — at least 3 of the four blind cells have a non-zero `peak_F` at `d = 1`,
   so the domain restriction excludes shells that carry data. Their values are printed in the ledger.
6. **One-digit typo** — `ρ = 0.55` (`x* = 0.993464052`) must be rejected at `1e-6`, enforced in the tests.

## 4a. Amendment A1 — one control was self-contradictory, fixed before any receipt existed

Control 4 as first written demanded that **every** pair of cells differ in `x*` by `> 1e-4`. C7 and C7p are
the same `(ρ, λ) = (0.35, 0.15)` at two rungs, so that clause can never hold: the control would have voided
every reading of this protocol for a reason that has nothing to do with the ceiling. A control that cannot
pass is the same defect as E13b's bar that could not judge — the instrument made unusable in the opposite
direction.

The amendment was made **before any receipt and before any ledger was written** (the check that surfaced it
was a `--mode quick` run, which emits nothing), it touches only control 4, and it cannot change the verdict
of any claim: controls decide whether the reading is void, not whether the ceiling holds. Control 4 now
compares every pair of cells with distinct `(ρ, λ)`. No threshold, cell, prediction, claim or stop condition
was touched.

This is exactly the kind of change that must be visible rather than silent, so it is recorded here, in the
commit message, and in §4aa of the status report.

## 5. What still falsifies this

Any admitted in-domain shell, at any of the seven cells, on either side, missing `x*` by more than `1e-6`
→ FAIL / `conjecture_wrong`, with no narrowing of the cells afterwards. The domain is frozen at `d ≥ 2`
and the cells are frozen above; if the ceiling fails at `ρ = 0.15` or `λ = 0.15`, that is a fact about the
formula and it will be recorded as one.

## 6. Relation to the earlier receipts

`de7707b4` (E13) stays FAIL, `483afd84` (E13b) stays INCONCLUSIVE, `65767317` (E13c) stays FAIL. E13d is a
new, narrower protocol; its receipt will say what it covers.

## 7. Stop conditions

Same as E13c: a cell with no peak history → QUARANTINED, no judgement; an instrument control failing →
`tool_wrong`, readings void; runtime over 20 minutes → QUARANTINED, do not shrink cells or `T_end`; any
post-run change to the cells, the domain, `SETTLE`, the tolerance or a prediction → void, re-freeze,
re-issue.
