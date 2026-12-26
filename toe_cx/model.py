"""PhysicsModel interface - plan 5.1, verbatim method set, with teeth.

A domain solver owns its own integrator/optimiser. This class only fixes the
vocabulary the common runner may call, so no domain assumption leaks into the
orchestration layer (plan 三: "只编排，不内嵌某个领域的物理假设").

Rules enforced here rather than left to documentation:
  * rhs() must not mutate `state` (checked by runner on a copy)
  * discrete models may implement step(); if so rhs() may raise NotImplemented,
    but then the convergence suite must vary the model's own resolution variable
  * observables() keys must be a superset of the contract's declared observable names
  * conserved_or_balance_terms() must name the balance it claims, or return {}
"""

from __future__ import annotations

import abc
from dataclasses import dataclass, field
from random import Random
from typing import Any, Mapping, Sequence


@dataclass
class ModelResult:
    """What one model evaluation returns before any evidence treatment."""
    model_id: str
    config_sha256: str
    observables: dict[str, float | None] = field(default_factory=dict)
    series: dict[str, Sequence[float]] = field(default_factory=dict)
    diagnostics: dict[str, Any] = field(default_factory=dict)
    constraints: dict[str, float | None] = field(default_factory=dict)
    balance: dict[str, float] = field(default_factory=dict)
    n_steps: int = 0

    def observable(self, name: str) -> float | None:
        return self.observables.get(name)


class PhysicsModel(abc.ABC):
    """State / equation / observable contract for any model admitted to L1-L2."""

    #: dotted id, e.g. "e01.local_causal_dag" - validated by the contract schema
    model_id: str = ""
    #: "reference_reimplementation" or "upstream" (adapters must state which)
    provenance: str = "reference_reimplementation"
    #: resolution variable used by ExperimentRunner.run_convergence_suite
    resolution_var: str = "dt"
    #: units of state variables, required whenever the model is dimensional
    state_units: Mapping[str, str] = {}

    def initialize(self, parameters: Mapping[str, Any], initial_state: Any,
                   rng: Random) -> Any:
        """Return the model's private state object. Must be deterministic in rng."""
        raise NotImplementedError

    def rhs(self, t: float, state: Any, controls: Mapping[str, Any] | None = None) -> Any:
        """d(state)/dt. Pure: implementations may not mutate `state`."""
        raise NotImplementedError

    def step(self, state: Any, dt: float, controls: Mapping[str, Any] | None = None) -> Any:
        """Optional native integrator, e.g. a discrete map or event-driven push."""
        raise NotImplementedError(f"{self.model_id}: native step() not implemented")

    def observables(self, state: Any) -> dict[str, float | None]:
        raise NotImplementedError

    def constraints(self, state: Any) -> dict[str, float | None]:
        """Violations to be reported, never silently minimised. 0.0 == satisfied."""
        return {}

    def conserved_or_balance_terms(self, state: Any) -> dict[str, float]:
        """Explicit energy/momentum/information balance. Never assume mechanical
        energy is conserved for dissipative systems (plan 四, 守恒与对称性)."""
        return {}

    #: ---- helpers available to implementations ----
    @staticmethod
    def ensure_pure(before: Any, after: Any, where: str) -> None:
        if before == after:
            return
        raise AssertionError(f"rhs/observables mutated state in place at {where}")

    def require_model_id(self) -> str:
        if not self.model_id or "." not in self.model_id:
            raise ValueError("PhysicsModel.model_id must be a dotted id, e.g. 'e01.local_causal_dag'")
        return self.model_id
