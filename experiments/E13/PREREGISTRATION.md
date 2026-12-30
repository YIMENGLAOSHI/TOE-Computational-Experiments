# E13 pre-registration — is the front's ceiling arithmetic?

**Frozen 2026-12-30, before the cells below were run.** E10d/E10e/E12 measured the front's *speed*.
None of them asked what the front's *amplitude* is, and the answer turns out to be available in closed
form from the rule alone. This protocol freezes that closed form and two cells that have never been
run, so the formula is tested rather than fitted.

## 0. What was already looked at before this file was frozen (disclosure, not permission)

The discipline in this repository is that a pre-registration is written before the numbers it judges
are produced. That was not possible here in the strict sense, and the record says so:

* A probe (`experiments/E13/probe_front_profile.py`, T=12, m=64, ρ=0.35, λ=0.05) was run first. It
  showed that the maximum value reached in each shell is **the same number to nine decimals for
  d = 1..10** — the front does not decay as it advances — and that this number is 0.992119779.
* The probe also showed that the *seed* (the first non-zero value an advancing shell ever shows)
  decays geometrically with radius, while the saturated ceiling does not. So the per-hop delay growth
  that E12 measured is a property of the seed, not of the ceiling.
* Having seen 0.992119779, I wrote down the fixed point of the update rule for a saturated interior
  node and got `1 - λ/(w·S)` with `S = 6 + 3ρ = 7.05`, i.e. 0.9921197793538. **The first cell is
  therefore a consistency check, not a blind prediction.**

Two things keep the exercise from being circular:

1. The two remaining cells (`ρ = 0`, `λ = 0.10`) have **never** been run in this repository at any m
   or T — `evidence/ledgers/E03*_receipt_index.json` shows the only ρ values ever executed are 0.35,
   0.7 and 1.0, and λ has been 0.05 throughout. The closed form makes a hard numeric prediction for
   both, and a formula that had been fitted to 0.992119779 would have no reason to land on them.
2. The formula contains no free constant. Given `λ`, `w`, `ρ` and the in-degree rule, the ceiling is
   determined; the only input that is not a tuned parameter is `S`, and `S` is read off the geometry
   (in-degree 9 for an interior node: 3 left + 3 same-column at weight 1, 3 right at weight ρ).

## 1. The object

A node's update, in the committed dynamics (`toe_cx/causal_model.py`), is a forward-Euler step of

    dx/dt = w · Σ_{u ∈ In(v)} f_uv · x_u(t - 1) · (1 - x_v) - λ · x_v

with `f_uv = ρ` when `u` lies to the right of `v` on the suppressed axis and `1` otherwise. Behind a
front every in-neighbour sits at the same value `x*`, and `x*` is the non-trivial root:

    w · S · x* · (1 - x*) = λ · x*     ⇒     x* = 1 - λ/(w · S),   S = 6 + 3ρ.

The claim is that the *maximum value each shell ever attains, on both sides, equals this `x*`* — the
front has a universal ceiling that is arithmetic, not a fitted or measured constant.

## 2. Cells (all frozen here; none may be added or dropped after the run)

| cell | ρ | λ | m | T |
|---|---|---|---|---|
| C1 | 0.35 | 0.05 | 64 | 12 |
| C2 | 0.00 | 0.05 | 64 | 12 |
| C3 | 0.35 | 0.10 | 64 | 12 |
| C1' | 0.35 | 0.05 | 256 | 12 |

Everything else is the committed reference configuration (`E03d.PARAMS`, `lattice_open_d2`,
`SEED_BASE`, `rho_axis=0`, source chosen by `E03d.choose_source`), untouched.

Predicted ceilings, computed from §1 and frozen here so that they are not transcribed from the run:

* C1: `1 - 0.05/(0.9·7.05)` = **0.992119779354**
* C2: `1 - 0.05/(0.9·6.00)` = **0.990740740741**
* C3: `1 - 0.10/(0.9·7.05)` = **0.984239558708**

## 3. Window and tolerance

Shell index `d` runs over **1..6** on both sides (`+` = the suppressed axis in the + direction, `−` =
the same axis in the − direction). The bound is set by a rule stated before looking, not by where the
numbers happen to be good: a shell saturates within about `d + 2` buckets, and a shell is admitted
only if `d + 2 ≤ 2T/3 = 8`, i.e. `d ≤ 6`. Shells 7..11 are **outside the window** and are recorded as
observations only; a mismatch there is expected (the front is still climbing) and is not a failure.

The ceiling is measured as the maximum over bucket-end snapshots of the field restricted to one shell,
so it is a lower bound on the true intra-bucket maximum. Tolerance: **|measured − x*| ≤ 1e-6** for
every shell in the window, in every cell and on both sides. The tolerance is not a measurement
precision estimate — it is one part in a million of the quantity, chosen so that a fit to the wrong
`S` (which is off by ≥ 1.4e-3) cannot sneak through.

## 4. Judgement rules (frozen)

* **C1_ceiling** — for each cell and side, every shell in 1..6 satisfies |measured − x*| ≤ 1e-6.
  PASS only if all four cells × two sides pass.
* **S1_grid** — the same holds at m=256 (cell C1'), i.e. the ceiling is a continuum object and not a
  substep artefact. PASS iff C1' matches its prediction within the same 1e-6 and the two rungs agree
  with each other within 1e-6.
* **S2_transfer** — the formula transfers to the two never-run cells: C2 and C3 each match their own
  predicted `x*` within 1e-6, *and* the C1 value 0.992119779 does **not** match them (it is off by
  1.4e-3 and 7.9e-3 respectively). This is the claim that the formula is arithmetic rather than a
  number copied from one cell.

Verdict: PASS only if C1_ceiling, S1_grid and S2_transfer all pass. Any failure is a FAIL of the
closed-form claim (`conjecture_wrong`), except a failure of the instrument controls in §5, which is
`tool_wrong` and voids the reading.

## 5. Controls (run and reported whether or not the claims pass)

1. **Cone control** — the closed form with `S = 3` (only the left column, as if the graph were the
   causal cone rather than a 3×3 block) gives 0.981481481. It must *not* match C1: |gap| > 1e-3.
2. **No-saturation null** — `x* = 1.000000000` must not match C1: |1 − 0.992119779| = 7.9e-3 > 1e-3.
3. **ρ-blind formula** — `1 - λ/(w·6)` (the formula with `S = 6`, i.e. forgetting the ρ column) must
   match C2 (it predicts exactly C2) and must fail on C1 and C3. This is the discriminating test: the
   same formula must be right for the right reason, not right once.
4. **One-digit typo** — `ρ = 0.55` in place of 0.35 (S=7.65, x*=0.993464052) must be rejected for C1
   by the 1e-6 tolerance. Enforced in `tests/test_e13.py`, like E12's typo control.

## 6. Verdict wording (frozen)

PASS: *"the front's ceiling is arithmetic: the maximum each shell attains equals 1 − λ/(w·S), S = 6 +
3ρ, at every shell in 1..6 on both sides of all four cells (worst |gap| = …), including two cells never
run before (ρ=0, λ=0.10), and it survives substep refinement to m=256."*

FAIL: *"the ceiling is not 1 − λ/(w·S): worst |gap| = … at …, so the saturation value is not booked
arithmetic and the analytic object for §5 has to be sought elsewhere."*

Neither wording may claim anything about the front's **speed**: E13 is about the ceiling. The speed
plateau of E12 remains a separate, unexplained reading.

## 7. Stop conditions

* A cell that fails to produce a non-zero shell in 1..6 → that cell is QUARANTINED and the run stops
  with no judgement (a missing shell is an instrument failure, not evidence).
* Any change to a cell, window, tolerance or prediction after the run → the run is void; a corrected
  protocol must be re-frozen and re-issued as a new receipt with the old one left in the history.
* Runtime over 30 minutes for the four cells → abandon and report QUARANTINED; do not trim cells.

## 8. Exclusivity

This protocol does not touch, re-open or reinterpret E10a–E10e, E11 or E12, and it does not re-fit any
of their numbers. It shares no free parameter with them: the only quantities it uses are λ, w and ρ.
