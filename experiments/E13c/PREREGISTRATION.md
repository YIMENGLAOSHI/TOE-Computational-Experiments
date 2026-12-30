# E13c pre-registration — the admission bar set by the claim, not by taste

E13b froze the admission rule at `1e-9` over two buckets and came back **INCONCLUSIVE**: every shell it
judged matched the closed form, but it judged only 8 of them, and **none** on the `-` side of C1. The bar
was three orders tighter than the claim it was protecting, so it refused to judge shells whose ceiling was
already known to better than the tolerance. That is the same class of mistake E11 recorded — an instrument
made finer than the question needs — and the fix is a *derivation* of the bar rather than a smaller number
picked by eye.

## 0. Disclosure

E13's full per-shell table and E13b's admission outcome (`483afd84`) are both known before this file was
frozen. E13c therefore does not test the closed form blind; it tests whether a bar derived from the claim
itself admits a non-vacuous set on both sides and whether that set still lands on `1 − λ/(w·S)`. The
counts are not frozen as predictions — only the rule is.

## 1. The bar, derived

A shell whose peak can still move by `δ` over two buckets has a ceiling known only to within `δ`. The
claim asserts equality to within `TOL = 1e-6`. If `δ > TOL`, the shell's own drift is larger than the
tolerance the claim is stated at, so the shell cannot distinguish "ceiling = x*" from "ceiling = x* ±
tolerance" — it may not be judged. If `δ ≤ TOL`, the drift is inside the claim's own resolution and the
shell is admissible.

Hence **SETTLE = TOL = 1e-6**, not a thousandth of it.

This is deliberately *looser* than E13b, and the direction matters: E13b's failure was that it judged
almost nothing. A rule that judges nothing cannot produce a false PASS, but it also cannot produce
knowledge; E13c keeps the non-vacuity requirement so that the looser bar cannot buy a cheap PASS either.

## 2. Everything else is E13b's (and E13's) protocol, unchanged

* Cells: C1 (ρ=0.35, λ=0.05, m=64), C2 (0.00, 0.05, 64), C3 (0.35, 0.10, 64), C1p (0.35, 0.05, 256).
  Nothing added, nothing dropped.
* `T = 12`, `T_end = 14`, `peak_T` = max over buckets 1..12, `peak_F` = max over 1..14, judged quantity
  `peak_F`. A shell is admitted iff `peak_F > 0` and `|peak_F − peak_T| ≤ SETTLE`.
* Predicted ceilings, unchanged and still not transcribed from any run:
  C1/C1p `1 − 0.05/(0.9·7.05)` = **0.992119779354**; C2 `1 − 0.05/(0.9·6.00)` = **0.990740740741**;
  C3 `1 − 0.10/(0.9·7.05)` = **0.984239558708**.
* Claim tolerance: `|peak_F − x*| ≤ 1e-6` on every admitted shell.

## 3. Claims (frozen)

* **C1_ceiling** — every admitted shell matches `x*` within `1e-6`; PASS also requires non-vacuity:
  **at least 8 admitted in total** and **at least 3 on each side of C1**.
* **S1_zero** — C2's `-` side is still exactly zero at `T_end = 14` (unchanged from E13b: it passed there).
* **S2_grid** — C1p (`m=256`) admits at least 3 shells on the `+` side and every admitted shell passes.

Verdict: PASS only if all three pass. INCONCLUSIVE if every judged shell matches but the counts fall short
— the non-vacuity rule is inherited verbatim, so a looser bar cannot convert "judged almost nothing" into
a success. A mismatch on admitted shells is FAIL / `conjecture_wrong`; a failed instrument control is
`tool_wrong` and voids the reading.

## 4. Controls (frozen)

1. **E13 reproduction** — `peak_F` equals E13's stored peak for the same cell/shell/side to `1e-12`.
2. **Admission is not free** — at least one shell rejected overall, and at least one rejected on C1's `-`
   side (with the looser bar this is a real risk, so it is a control rather than a remark).
3. **Cone-only formula** — `S=3` gives 0.981481481, which must miss C1 by `> 1e-3`.
4. **One-digit typo** — `ρ=0.55` (x*=0.993464052) must be rejected at `1e-6`, enforced in the test file.

## 5. Relation to E13b's receipt

`483afd84` stays INCONCLUSIVE and is not re-issued. E13c is a new protocol with a derived bar, and its
receipt will say so. Neither supersedes E13's FAIL.

## 6. Stop conditions

Same as E13b: a cell with no peak history → QUARANTINED; runtime over 20 minutes → QUARANTINED; any
post-run change to the bar, cells, `T_end`, tolerance or predictions → void, re-freeze, re-issue.
