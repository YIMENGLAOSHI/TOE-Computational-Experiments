# E13f — the ceiling has a rate, and the rate knows the delay

Frozen before any cell of this protocol is run. The only execution before this freeze is a
`--mode smoke` pass on the reference cell C1, used to prove the instrument records what it
claims to record; C1 is not blind, and the two never-run cells were not touched (§0.3).

## 0. Disclosure

1. **What is new here is a rate, not a value.** E13e settled where the front stops
   (`x* = 1 - lam/(w*S)` on arrived shells, d >= 2). It said nothing about how fast a shell
   gets there. The same linearisation that produces the fixed point also produces a decay
   constant for the distance to it, and that constant is a different number from the naive
   `w*S - lam`, because the coupling is lagged by exactly one bucket (§1.1).
2. **The rate statement is derived from the committed integrator, not fitted to it.** The
   one-bucket lag is a property of the code (`hist[len-1-m]`, `hist` appended once per
   sub-step, `ds = 1/m`), read from `toe_cx/causal_model.py` before writing this file. The
   derivation is reproduced in §1.1 so it can be checked without running anything.
3. **Blind weight is thinner than in E13d/E13e, and this file says so.** The two never-run
   cells are C10 (rho=0.25, lam=0.05) and C11 (rho=0.45, lam=0.03), plus C11p as the m=256
   rung of C11. Their predicted decay constants are 3.8466, 4.3759 and 4.3431 against C1's
   3.9265: the blind cells sit 2.0%, 11.4% and 10.6% away from the reference, which is inside
   or barely outside the 3% bar. So **this protocol cannot tell the cells apart**; its
   discriminating power is against the delay-free null, which is 53–60% away (§1.2). A PASS
   here means "the rate is the delayed root", not "we resolved rho-dependence".
4. **The observable is an envelope.** A shell's recorded value is the maximum over its nodes,
   the same observable E13–E13e used. Nodes in a shell arrive at different times, so early on
   the envelope is not one trajectory. Asymptotically every node solves the same linear
   operator, so the envelope and every node share the same decay constant; a FAIL would
   therefore not be explainable as "the envelope is not a trajectory", and §5 says what it
   would mean instead.
5. **Nothing here reopens the conditional ceiling.** The claim is stated only on shells E13e
   already admits (d >= 2, arrived, stationary). It is not evidence about d = 1, about lam
   outside [0.02, 0.15] or rho outside [0, 0.90], and it is not a statement about the front's
   speed (E12's plateau stays out).

## 1. The statement

### 1.1 Derivation (no data)

Write the shell value as `x = x* - d`, the lagged input sum as `S x* - s` with `s` the lagged
perturbation sum, and use `lam = w*S*(1 - x*)`, hence `w*S*x* + lam = w*S` and
`w*(1 - x*)*S = lam`. Expanding the committed rule `dx/dt = w*s(t-tau)*(1-x) - lam*x` to first
order in `d`:

    d(d)/dt = -w*S*d + lam*s(t-tau)          ... (*)

with `tau = 1` bucket, because the retarded snapshot sits `m` sub-steps back and one bucket is
`m` sub-steps. To first order `s` is the same operator applied to `d`, so the scalar form
`d(d)/dt = lam*d(t-1) - w*S*d(t)` carries the rate. Its characteristic equation is

    kappa = w*S - lam*exp(kappa),            ... (R)

i.e. the per-bucket attenuation is `r = exp(-kappa)` with `kappa` the root of (R). Two
consequences, both checkable in advance:

* the delay-free reading of the same closed form is `kappa = w*S - lam` and is **wrong** by
  53–60% in every cell of this protocol;
* `kappa` depends on `m` only through the sub-step discretisation of (*): 3.9265 at m=64 vs
  3.9013 at m=256 for C1, 4.3759 vs 4.3431 for C11, i.e. 0.6–0.8%.

The predicted value used below is obtained by iterating the sub-step recursion

    d[n+1] = d[n] + (1/m)*(lam*d[n-m] - w*S*d[n])

from a flat seed for 60 buckets and taking the per-bucket ratio at the end. This is a
deterministic computation from `(w*S, lam, m)` alone; it is done in `run_e13f.py::kappa_pred`
and the numbers it returns are printed in the ledger, so the reader can re-derive them.

### 1.2 Tolerance, derived not chosen

The only term dropped from `d(d)/dt` is `-w*s*d`, whose size relative to `-w*S*d` is
`s/S ~ d/x*`. Inside the window `d/x* <= 1e-2` that is at most 1% on `kappa`; double-precision
noise at `d/x* ~ 1e-9` is 1e-7 relative. The bar is therefore frozen at **3% on `kappa`**, and
the smallest gap to the delay-free alternative in the four cells is 53%, i.e. 17x the bar.

### 1.3 The estimator, frozen

For each admitted shell, with `d[b] = peak_F - peak[b]` (the distance to the shell's own
measured final value, so no closed form enters the estimator):

* a *usable pair* is a bucket `b` with `0 < d[b+1] < d[b]`, `d[b]/peak_F <= 1e-2` and
  `d[b+1]/peak_F >= 1e-9`;
* a shell is *judged* iff it has at least **2** usable pairs;
* `kappa_meas = (ln d[first] - ln d[last]) / (b_last - b_first)` over the usable window.

`peak_F`, the admission rule (`d >= 2`, `arrival <= T_end - K_ref` by `epsilon_onset = 1e-6`,
`|peak_F - peak_T| <= SETTLE = 1e-6`) and `K_ref = 4` are E13e's, unchanged, so this protocol
judges a subset of what E13e already judged.

## 2. Cells, constants

| cell | rho | lam | m | role |
|---|---|---|---|---|
| C1 | 0.35 | 0.05 | 64 | reference (reproduction of E13e's peaks) |
| C10 | 0.25 | 0.05 | 64 | never run |
| C11 | 0.45 | 0.03 | 64 | never run |
| C11p | 0.45 | 0.03 | 256 | never run, second rung |

`T = 12`, `T_end = 14`, `D_MAX = 11`, `D_MIN = 2`, `W = 0.9`, `S = 6 + 3*rho`,
`ONSET = SETTLE = 1e-6`. Predicted `kappa`: C1 3.9265, C10 3.8466, C11 4.3759, C11p 4.3431.
Delay-free alternative `w*S - lam`: 6.2950, 6.0250, 6.5850, 6.5850.

## 3. Claims, non-vacuity, controls

**C1_rate.** Every judged shell has `|kappa_meas - kappa_pred| <= 0.03*kappa_pred`.

**S1_blind_counts.** C10, C11 and C11p each judge at least 2 shells on the plus side.

**S2_second_rung.** C11p judges at least 2 shells on the plus side and they satisfy C1_rate.

Non-vacuity: at least **7** judged shells in total across the four cells.

Controls, all frozen:

1. C1's `peak_F` reproduces E13e's stored values to 1e-12 (same observable, same run).
2. the decay is real: every judged shell's `kappa_meas > 0` and its window drops by at least a
   factor of 10, otherwise "a rate" is a fit to noise.
3. the delay-free null is rejected: every judged shell has
   `|kappa_meas - (w*S - lam)| > 0.3*(w*S - lam)`; if a shell is compatible with the no-delay
   root, the measurement is not resolving the thing this protocol is about.
4. the prediction has power in every cell: `|kappa_pred - (w*S - lam)| > 0.3*(w*S - lam)`
   for all four cells, so no cell is decided by a number the delay does not move.
5. the rate is `m`-free as predicted: `|kappa_meas(C11) - kappa_meas(C11p)| <= 0.03*kappa_pred(C11)`
   over their shared shell set, which is the one place the sub-step discretisation could show.

## 4. Verdict

* **PASS** iff C1_rate on all judged shells and S1 and S2, with the non-vacuity count met and
  all five controls ok.
* **INCONCLUSIVE** iff every judged shell matches but the counts are short; the text says
  which count.
* **FAIL / conjecture_wrong** iff some judged shell misses the 3% bar; the text names the
  shell, its `kappa_meas`, its `kappa_pred` and the no-delay value side by side.
* **FAIL / tool_wrong, readings void** iff a control fails.

Reason strings are 400 characters and get truncated, so the verdict carries `verdict_text`
and, when present, a separate `diagnosis` reason (the E13d lesson).

## 5. What a FAIL would mean

A miss on a shell that is arrived, d >= 2, stationary, monotone in the window and inside the
1e-2 window is not an envelope artefact: all nodes of a shell obey the same linear operator
and share its root. It would mean the scalar form (*) is wrong - e.g. the lag is not one
bucket, or `lam` does not multiply the lagged sum with the sign used here - and the fix is to
read the lag arithmetic again against a measurement, not to widen the window or the bar.

## 4a. Amendment A1 — the bucket-end envelope is disqualified before the blind cells run

Disclosure first: the smoke pass on C1 (§0.3) showed that the pre-registered observable does not
carry a rate, and this amendment is written **after** seeing C1 and **before** running any
never-run cell. It changes no number: the cells, the window, the bar and the estimator stay as
frozen in §1-§2. What it adds is a rule for what happens when the observable itself is unfit.

**The evidence.** On C1 the bucket-end shell maximum is not a single exponential. For the plus
side shell d=3 the consecutive ratios of the distance to `peak_F` read, over buckets 10-14,
0.0244, 0.1357, 0.4615, 0.0163, 0.0026 - a staircase, not `exp(-kappa)` with any one `kappa`.
The frozen estimator over the same window returns 2.13 (d=1), 2.09 (d=2), 2.13 (d=3), 2.25
(d=4), 2.42 (d=5), 2.04 (minus d=1), against a predicted 3.9265.

**Why.** The lattice is 33x33 sites carrying 14 intra-site states each (`n = 15246 = 1089 * 14`,
source at (16,16)). A shell is 462 sub-nodes, and the observable is their maximum. Nodes at the
same x-distance are at different intra-site states and different transverse positions, so their
tails have different amplitudes and phases; the maximum of the set is an envelope whose local
log-slope jumps whenever the argmax changes. §0.4 asserted this could not happen because all
nodes share one linear operator - that argument was wrong about the *observable*: sharing a root
makes every node decay with the same `kappa` only in its own tail, not in the maximum of tails
that start at different phases.

**The rule, frozen.** The rate claim is claimable only on an observable that qualifies as a
trajectory. Qualification of the reference cell C1: over the shells the estimator judges, the
pairwise `kappa` inside the window must have coefficient of variation <= 0.15, i.e. the log drop
must be a straight line, not a staircase. If C1 fails qualification, the verdict is
**FAIL / tool_wrong, readings void**, the four cells are still reported for the record, and none
of the readings counts as evidence for or against the delayed root. The alternative - picking
the sub-node whose series happens to look exponential - is the red line this repo keeps: it
would choose the observable after seeing which one passes.

**What would then be needed.** A sub-step recording of a single node's value (E09's
`track_inputs` pattern: default-off, with `ci/check_no_drift.py` proving the committed numbers
are unchanged). The rate lives inside one bucket, because a node crosses from below onset to
within 1% of `x*` inside a single bucket at these parameters. That is a separate protocol; this
one does not pretend to have tested the rate.

## 5a. Amendment log

* A1 (2026-12-30, before any never-run cell): bucket-end envelope disqualified as a rate carrier
  on C1 evidence; qualification rule and tool_wrong verdict path added; no numeric change.
