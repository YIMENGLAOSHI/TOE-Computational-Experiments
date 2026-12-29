"""Power bars and decision points: could the gate refuse a verdict the rule had already earned?

Every protocol after E09b carries two separate lines that are not derived from each other:

  * a **power bar** - "the interval must be this narrow before the run is allowed to judge"
    (E09d/E09f: ``delta_f <= 0.25``);
  * a **decision rule** - "if the interval clears the decision point, the conjecture is refuted"
    (E09d/E09f: ``f_hi <= 0.5`` -> ``rejected / conjecture_wrong``).

They are written by different arguments at different times, and nothing in the repository ever
compared them. E09f then landed between the two: at m=512 the interval was narrow enough to clear
the decision point (``f_hi = 0.370244 <= 0.5``) and still too wide for the power bar
(``delta_f = 0.486002 > 0.25``), so the gate refused a refutation the rule had already produced. That
refusal was *correct procedure* - the bars were frozen before the run and may not be moved afterwards -
but the incoherence itself is a defect in how the bars were designed, and it is detectable without
looking at any data.

The relation is arithmetic. If the point estimate sits at ``c`` and the decision point at ``d``, then
the half-width needed to exclude ``d`` is ``|d - c|``. A power bar ``B`` stricter than that number can
therefore refuse intervals that already exclude ``d``; the range ``(|d-c| - B)`` of half-widths is the
zone where the gate swallows the rule. The reverse gap - a gate slacker than the rule - is not
dangerous, but it is not a guarantee either: passing the gate then says nothing about clearing the
decision point.

The module is pure arithmetic: no I/O, no observation, no lattice, no regime choice. It reports; it
never adjudicates, and nothing here may be used to rewrite a historical verdict.
"""

from __future__ import annotations

# Verdicts of `coherence`. Named so downstream tools can switch on them without re-deriving booleans.
COHERENT = "coherent"            # bar == the half-width the decision rule needs: the gate is redundant
POWER_STRICTER = "power_stricter"  # bar < needed: the gate can swallow an earned verdict
POWER_SLACKER = "power_slacker"    # bar > needed: passing the gate does not imply the rule is met
DEGENERATE = "degenerate"          # the point estimate sits on the decision point


def exclusion_halfwidth(centre: float, decision: float) -> float:
    """Half-width of the shortest symmetric interval about `centre` that excludes `decision`."""
    return abs(decision - centre)


def coherence(centre: float, half: float, decision: float, power_bar: float) -> dict:
    """Audit one (interval, decision point, power bar) triple.

    `half` is the half-width actually measured (``(f_hi - f_lo) / 2`` for a fraction interval), so
    ``2 * half`` is the width the power bar normally bounds.

    Returns a plain dict of numbers and booleans plus a `verdict` and a one-line `note`. Every field
    is derived here; callers must not recompute or override them.
    """
    need = exclusion_halfwidth(centre, decision)
    # The interval excludes `decision` exactly when neither endpoint straddles it.
    decision_met = (centre + half <= decision) or (centre - half >= decision)
    gate_met = half <= power_bar
    if need == 0.0:
        verdict = DEGENERATE
    elif power_bar < need:
        verdict = POWER_STRICTER
    elif power_bar > need:
        verdict = POWER_SLACKER
    else:
        verdict = COHERENT
    # Width the gate refuses even though the decision rule would already accept the interval.
    swallow_zone = (need - power_bar) if verdict == POWER_STRICTER else 0.0
    # How much wider the *measured* interval could have been and still cleared the decision point.
    headroom = need - half
    swallowed = bool(decision_met and not gate_met and verdict == POWER_STRICTER)
    if verdict == DEGENERATE:
        note = "point estimate lies on the decision point; no symmetric interval can exclude it"
    elif swallowed:
        note = ("the decision rule is already satisfied while the power bar is not: "
                "the gate swallowed a verdict the rule had earned")
    elif verdict == POWER_STRICTER and decision_met:
        note = "decision rule satisfied and power bar satisfied; the gate is stricter but idle here"
    elif verdict == POWER_STRICTER:
        note = "power bar is stricter than the decision rule needs; it is idle at this interval width"
    elif verdict == POWER_SLACKER and decision_met and gate_met:
        note = "both lines met; the gate is slacker than the rule, so the rule carried the verdict"
    elif verdict == POWER_SLACKER and gate_met:
        note = "gate passed without clearing the decision point: passing the gate is not evidence"
    elif verdict == POWER_SLACKER:
        note = "gate is slacker than the decision rule; neither line is met here"
    else:
        note = "bar and decision rule need the same half-width"
    return {
        "centre": centre,
        "half": half,
        "width": 2.0 * half,
        "decision": decision,
        "power_bar": power_bar,
        "halfwidth_needed_to_exclude": need,
        "bar_over_need": (power_bar / need) if need else None,
        "decision_met": bool(decision_met),
        "gate_met": bool(gate_met),
        "swallowed": swallowed,
        "swallow_zone": swallow_zone,
        "headroom": headroom,
        "verdict": verdict,
        "note": note,
    }


def sensitivity(bar: float, effect: float) -> dict:
    """Audit a *consistency / explained-fraction* criterion whose bar is compared to an effect size.

    E09b's disease in one line: a bar wider than the effect it is supposed to resolve cannot
    distinguish "the conjecture explains the effect" from "it explains nothing", because a model that
    reproduces none of the effect still passes. The repo's rule after E09b: `bar < effect`, always,
    and written down at registration time.

    `effect` is the size of the quantity being explained (E09b: ``|A - A_lin| = 0.017755``); `bar` is
    the registered tolerance on the residual.
    """
    if effect <= 0.0:
        raise ValueError("effect size must be positive: a zero effect cannot be resolved by any bar")
    resolvable = bar < effect
    return {
        "bar": bar,
        "effect": effect,
        "bar_over_effect": bar / effect,
        "resolvable": bool(resolvable),
        "verdict": "resolvable" if resolvable else "uninformative",
        "note": ("bar narrower than the effect: a model reproducing none of it fails"
                 if resolvable else
                 "bar at least as wide as the effect: a model reproducing none of it also passes"),
    }


def rejection_margin(observed: float, bar: float) -> dict:
    """Audit a *refutation* criterion: how far the observation sits beyond the bar it must exceed.

    Refutations are the one criterion class where a power bar is irrelevant - the question is not
    "could it have been resolved" but "by how much was it missed". Reported for completeness so the
    historical audit covers all three criterion shapes in this repository.
    """
    if bar <= 0.0:
        raise ValueError("bar must be positive")
    ratio = observed / bar
    return {
        "observed": observed,
        "bar": bar,
        "ratio": ratio,
        "robust": bool(observed > bar),
        "verdict": "robust" if observed > bar else "not_refuted",
        "note": ("observation exceeds the bar; power is irrelevant to a refutation"
                 if observed > bar else "observation does not exceed the bar"),
    }
