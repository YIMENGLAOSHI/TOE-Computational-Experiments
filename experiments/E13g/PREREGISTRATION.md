# E13g — a node's tail, at sub-step resolution

Frozen before the never-run cells of this protocol are executed. §0.4 discloses what the instrument
validation on C1 already showed; that disclosure is why this protocol is expected to fail, and why
it is still worth issuing.

## 0. Disclosure

1. **Why this protocol exists.** E13f (receipt `419ea9b7`) pre-registered an instrument qualification,
   it bit, and its verdict was `tool_wrong` with the readings void: the bucket-end shell maximum is a
   maximum over 462 sub-nodes and its tail is a staircase. E13f's A1 named the fix - record a *named
   node* at every sub-step, E09's `track_inputs` pattern, default-off. This is that protocol.
2. **The claim is the one E13f's derivation implies.** E13f derived
   `d(delta)/dt = lam*delta(t-1) - w*S*delta(t)`, hence the root of `kappa = w*S - lam*exp(kappa)`.
   If a single node obeys that equation, its sub-step tail must decay at that root and at nothing
   else. E13g tests exactly that, on named nodes, with no envelope in the way.
3. **The instrument validation already shows the answer, and this file says so.** Before freezing,
   one node of C1 (layer 5, site `x_src+2`) was recorded at 64 sub-steps per bucket. Its local rate
   is not one number: over `delta/x*` in 1e-2..1e-3 it reads 6.477, in 1e-3..1e-4 it reads 6.431,
   1e-4..1e-5 reads 6.169, 1e-5..1e-6 reads 5.162, 1e-6..1e-7 reads 2.666, 1e-7..1e-8 reads 1.558.
   The rate slides as the distance shrinks. C1 is a reference cell, not blind, and nothing was
   adjusted after seeing this: the windows below are E13f's, unchanged.
4. **Consequence, stated before the run.** C1 is expected to FAIL both claims. The protocol is issued
   anyway because (i) a negative that is only visible in a scratch probe is not a record, and (ii) the
   never-run cells (lam=0.10, rho=0.75 and rho=0.20) ask whether the slide is a property of the
   reference parameters or of the architecture. A FAIL here is a measurement of the slide, not a
   refutation of the ceiling: E13e's conditional value claim is untouched.
5. **The architecture, read from the code before writing this file.** `lattice_open_d2` is a
   time-layered open lattice: node index = layer * 1089 + site, `pos` is the 2-D site, in-degree 9
   from the previous layer. So a node's inputs are fixed nodes one layer back, and its input sum is
   those nodes' values one bucket in the past. A node whose parents have already settled sees a
   constant input and should decay at `w*S`; a node whose parents are still moving inherits their
   motion. The slide in §0.3 is the measurement of which of the two dominates, band by band.

## 1. The claims

**C1_root.** For every judged node, `kappa_meas` over the frozen window `delta/peak in [1e-4, 1e-2]`
equals the delayed root within 2%.

**S1_single_rate.** A single rate exists at all: on every judged node the three bands
`1e-2..1e-3`, `1e-3..1e-4`, `1e-4..1e-5` agree within 5% (max/min <= 1.05). Without S1, C1's
"within 2% of something" cannot be about a rate.

**S2_blind_counts.** Each never-run cell judges at least 2 nodes on the plus side.

Why 2% for C1: the estimator is the log drop of `peak - v` at sub-step resolution, the window is
E13f's 1e-4..1e-2, and the one dropped term in the linearisation is `-w*sigma*delta`, whose relative
size is `delta/x* <= 1%` at the window edge; 2% is that plus double-precision noise.
Why 5% for S1: the same term differs by a factor 100 across the bands, so a genuinely single rate
must agree far better than the band span allows.

## 2. Cells and nodes

| cell | rho | lam | m | role |
|---|---|---|---|---|
| C1 | 0.35 | 0.05 | 64 | reference (already probed in §0.3) |
| C12 | 0.75 | 0.10 | 64 | never run |
| C13 | 0.20 | 0.10 | 64 | never run |
| C12p | 0.75 | 0.10 | 256 | never run, second rung |

Nodes: layer `t` in {4,5,6,7}, side in {+1,-1}, `d` in {2,3}, i.e. sixteen nodes per cell, all chosen
from geometry alone (`pos` and `layers`), none chosen by its value. `T_END = 14` buckets, so a node at
layer 7 has seven buckets of tail.

## 3. Controls

1. the probe is default-off: with `track_values` absent, `state.tracked_values` is empty and `state.x`
   is bit-identical to the same run without the probe key (also asserted in `tests/test_e13g.py`);
2. the window is populated: every judged node has at least 20 sub-steps inside `[1e-4, 1e-2]` and all
   three bands non-empty, otherwise "20 sub-steps" is doing the work;
3. the delay-free null is rejected on the same window: `|kappa_meas - (w*S - lam)| > 0.3*(w*S - lam)`
   is *not* required here (the slide may pass through the null); instead, control 3 states whether the
   frozen window reading sits closer to the null than to the root, because that is what a FAIL means;
4. every cell's predicted root is more than 30% from the delay-free value, so no cell is decided by a
   number the delay does not move;
5. the m-rung: C12 and C12p share `(rho, lam)`, so their judged nodes must report rates agreeing within
   10% (the sub-step discretisation shifts the root by 0.6-0.8%, not more).

## 4. Verdict

* **PASS** iff C1_root and S1_single_rate on every judged node, S2 met, and controls 1,2,4,5 ok.
* **FAIL / conjecture_wrong** otherwise, with the text naming one node's measured rate, its root and
  the delay-free value, and a `diagnosis` reason carrying the band-by-band slide.
* **FAIL / tool_wrong, readings void** if control 1, 2, 4 or 5 fails.

## 5. What each outcome means

* If C1_root and S1 hold: a node's tail is the delayed root, and E13f's void reading becomes a
  published number with the envelope blamed and nothing else.
* If S1 fails and the band rates decrease monotonically: the relaxation is a **cascade** - each node's
  input sum is a set of parents that are themselves relaxing, so the deepest, slowest parent sets the
  tail. Then no scalar rate exists for this family, and the honest statement is about the cascade, not
  about a root. That is the outcome §0.3 predicts, and it would close the "rate" question as
  *answered negatively* rather than left open.
* If the band rates increase: the node is still being driven upward and `peak` is not its asymptote;
  that would be a measurement defect (control 2's window is measuring the rise, not the tail).

## 6. Amendment log

(none yet)
