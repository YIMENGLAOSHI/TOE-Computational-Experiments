# E13b pre-registration — the ceiling, judged only where the shell has stopped moving

E13 froze "shells 1..6, both sides" and FAILED, for a reason that was invisible from the frozen rules
alone: `d+2 <= 2T/3` admitted shells that were still climbing. E13b replaces the hand-set window with a
**mechanical admission rule** that cannot be tuned to the data: a shell is judged only if its own peak
stops moving, and only if it is non-zero.

## 0. What was already looked at before this file was frozen (disclosure)

E13's per-shell table has been seen, in full, before this protocol was written. In particular it is known
that (a) the `+` side matches the closed form to `2e-8` wherever the shell is saturated, (b) the `-` side
gaps grow geometrically with radius at T=12, and (c) at `rho=0` every `-` shell is exactly zero.

So E13b is **not a blind test of the formula** — that test was E13's `+` side, and it passed there. What
E13b tests is the *rule*: with a mechanical admission criterion frozen before the run, does the same
number survive on **both** sides and on the grid-refined rung, and does the `rho=0` zero reproduce at a
different T? A rule that had been chosen to fit the answer would have no reason to hold on the `-` side,
which E13's window never reached cleanly.

The formula, its constants and its three predicted values are unchanged from E13. No new parameter.

## 1. The object

Unchanged: a saturated node solves `w·S·x*(1-x*) = λ·x*`, so

    x* = 1 - λ/(w·S),    S = 6 + 3ρ

The question is not *whether* that is the ceiling where saturation is complete (E13 answered that on the
`+` side); it is whether the statement survives once admission is decided by the shell's own behaviour
instead of by a window I chose.

## 2. Admission rule (frozen, mechanical, no free window)

Each cell is integrated once, to `T_end = 14` buckets, recording for every shell `d` the maximum the field
attains in that shell after each bucket end.

* `peak_T(d)` = max over buckets 1..12; `peak_F(d)` = max over buckets 1..14.
* A shell is **admitted** iff both hold:
  1. `peak_F(d) > 0` — a shell with no activity cannot test a ceiling;
  2. `|peak_F(d) - peak_T(d)| <= 1e-9` — the shell stopped moving. The bar is a thousandth of the claim
     tolerance: a shell whose ceiling still drifts by more than `1e-9` over two buckets may not be called
     a fixed point to `1e-6`.
* The judged quantity is `peak_F(d)`. Shells that fail admission are reported with their numbers and are
  **not** evidence either way.

`T_end = 14` is fixed here, not fitted: it is `T=12` plus exactly the two buckets the stationarity test
needs, and it is the same two-bucket extension for every cell.

## 3. Cells (identical to E13; nothing added, nothing dropped)

| cell | ρ | λ | m | predicted x* |
|---|---|---|---|---|
| C1 | 0.35 | 0.05 | 64 | 0.992119779354 |
| C2 | 0.00 | 0.05 | 64 | 0.990740740741 |
| C3 | 0.35 | 0.10 | 64 | 0.984239558708 |
| C1p | 0.35 | 0.05 | 256 | 0.992119779354 |

Shells `d = 1..11` are recorded (the lattice allows it); admission decides which of them are judged, so no
upper window is declared. Both sides, `rho_axis = 0`, everything else E03d's committed reference
configuration.

## 4. Claims and judgement rules (frozen)

* **C1_ceiling** — every admitted shell, on every cell and both sides, satisfies
  `|peak_F(d) - x*| <= 1e-6`. PASS iff all admitted shells pass **and** the protocol is not vacuous:
  at least 8 shells admitted in total, and at least 3 admitted on each side of C1.
* **S1_zero** — at `rho=0` the `-` side is still exactly zero at `T_end=14` (it was at T=12; this says the
  structural statement is not a transient artifact of the shorter run). PASS iff every `-` shell of C2 has
  `peak_F = 0.0` exactly.
* **S2_grid** — the same admission rule applied to `C1p` (m=256) admits at least 3 shells on the `+` side
  and every admitted shell there passes. PASS iff both.

Verdict: PASS only if C1_ceiling, S1_zero and S2_grid all pass. A failure of C1_ceiling is
`conjecture_wrong`; a failure of the §5 instrument controls is `tool_wrong` and voids the reading.

**Vacuous pass is forbidden**: if total admitted shells < 8, or C1 admits < 3 per side, the verdict is
`INCONCLUSIVE` even when every admitted shell matches. A rule that judges almost nothing must not be
recorded as a success.

## 5. Controls (reported whether or not the claims pass)

1. **E13 reproduction** — `peak_T` at T=12 must equal the values E13's ledger stored for the same cell,
   shell and side, to `1e-12`. This is an instrument check: if the longer run does not reproduce the
   shorter one on the first 12 buckets, the recording convention changed and nothing else is admissible.
2. **Admission is not free** — the number of rejected shells must be non-zero (a rule that admits
   everything is not a stationarity test), and at least one shell must be rejected on the `-` side of C1.
3. **Cone-only formula** — `S=3` gives 0.981481481, which must miss C1 by `> 1e-3`.
4. **One-digit typo** — `rho=0.55` (x*=0.993464052) must be rejected by `1e-6`, enforced in the test file.

## 6. Verdict wording (frozen)

PASS: *"with a mechanical admission rule (a shell is judged only if its peak stops moving to 1e-9 and is
non-zero), the ceiling equals 1 − λ/(w·S) on N admitted shells across both sides of all four cells (worst
|gap| = …), the ρ=0 `-` side is still exactly zero at T=14, and the m=256 rung admits and passes the same
way."*

FAIL: *"the ceiling does not hold on admitted shells: worst |gap| = … at …"*

INCONCLUSIVE: *"the admission rule judged fewer than 8 shells (fewer than 8 total, or fewer than 3 per
side of C1), so nothing is claimed."*

No wording may describe x* as a speed, a propagation rate, or an asymptote.

## 7. Stop conditions

* Any cell that fails to record a peak history → QUARANTINED, no judgement.
* Total runtime over 20 minutes → QUARANTINED; do not shrink cells or T.
* Any post-run change to the admission rule, `T_end`, cells, tolerance or predictions → the run is void;
  a corrected protocol is re-frozen and re-issued as a new receipt, the old one left in history.

## 8. Exclusivity

Does not re-open E10a–E10e, E11, E12 or E13; does not re-fit their numbers. Uses only λ, w, ρ and the
geometry. E13's receipt stays FAIL — E13b supersedes nothing.
