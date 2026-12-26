"""ExperimentRunner: executes a PhysicsModel under a frozen Contract.

Responsibilities (plan 5.1): configuration, records, controls, error, artefacts.
It never invents physics: integration is either the model's native step, or a
neutral RK4 over model.rhs when the model declares mode="ode".
"""

from __future__ import annotations

import json
import time
from pathlib import Path
from random import Random
from typing import Any, Callable, Iterable, Mapping, Sequence

from .contract import Contract, utcnow
from .hashing import canonical_json, sha256_json
from .model import ModelResult, PhysicsModel


class RunnerError(RuntimeError):
    pass


def rk4_step(f: Callable[[float, Any, Mapping | None], Sequence[float]],
             t: float, y: list[float], dt: float, controls: Mapping | None = None) -> list[float]:
    k1 = f(t, y, controls)
    k2 = f(t + dt / 2, [a + dt / 2 * b for a, b in zip(y, k1)], controls)
    k3 = f(t + dt / 2, [a + dt / 2 * b for a, b in zip(y, k2)], controls)
    k4 = f(t + dt, [a + dt * b for a, b in zip(y, k3)], controls)
    return [a + dt / 6 * (p + 2 * q + 2 * r + s)
            for a, p, q, r, s in zip(y, k1, k2, k3, k4)]


class ExperimentRunner:
    def __init__(self, contract: Contract, *, strict_purity: bool = True):
        self.contract = contract
        self.strict_purity = strict_purity

    # ---------------------------------------------------------------- execution
    def run(self, model: PhysicsModel, config: Mapping[str, Any], *,
            rng_seed: int | None = None) -> ModelResult:
        model.require_model_id()
        params = {**self.contract.param_map(), **dict(config.get("parameters", {}))}
        if "resolution" in config:
            params[model.resolution_var] = config["resolution"]
        seed = config.get("seed", rng_seed)
        if seed is None:
            raise RunnerError("seed must be explicit - unlocked randomness cannot be reproduced")
        rng = Random(seed)
        t0 = time.perf_counter()
        state = model.initialize(params, config.get("initial_state"), rng)
        mode = getattr(model, "mode", "ode")
        n_steps = 0
        if mode == "ode":
            dt = float(params[model.resolution_var])
            t_end = float(config["t_end"])
            controls = config.get("controls", {})
            y = [float(v) for v in state]
            for i in range(int(round(t_end / dt))):
                y = rk4_step(model.rhs, i * dt, y, dt, controls)
                n_steps += 1
            state = y
        elif mode in ("native", "discrete_map"):
            controls = config.get("controls", {})
            dt = float(config.get("sweep_dt", 1.0))
            steps = int(config.get("n_steps") or round(float(config["t_end"]) / dt))
            for _ in range(steps):
                state = model.step(state, dt, controls)
                n_steps += 1
        else:
            raise RunnerError(f"unknown model mode {mode!r}")

        obs = dict(model.observables(state))
        if self.strict_purity:
            self._assert_repeatable(model, obs, state)
        declared = set(self.contract.observable_names())
        if not declared <= set(obs):
            raise RunnerError(f"model omits contract observables: {sorted(declared - set(obs))}")
        result = ModelResult(
            model_id=model.model_id,
            config_sha256=sha256_json({"config": dict(config), "params": params, "mode": mode}),
            observables={k: _num(v) for k, v in obs.items()},
            series=dict(config.get("collect_series", {}) or {}),
            diagnostics={"mode": mode, "n_steps": n_steps, "seed": seed,
                         "provenance": model.provenance,
                         "runtime_ms": round((time.perf_counter() - t0) * 1000, 3)},
            constraints={k: _num(v) for k, v in dict(model.constraints(state)).items()},
            balance={k: float(v) for k, v in dict(model.conserved_or_balance_terms(state)).items()},
            n_steps=n_steps,
        )
        return result

    @staticmethod
    def _assert_repeatable(model: PhysicsModel, obs: Mapping[str, Any], state: Any) -> None:
        """observables() must be a read-only view: calling it twice gives equal output."""
        try:
            again = dict(model.observables(state))
        except Exception as exc:            # a second call that crashes is a tool bug
            raise RunnerError(f"observables() not repeatable: {exc}") from exc
        if again != obs:
            raise RunnerError("observables() differed between two calls on the same state "
                              "(observable layer mutates state, or model is nondeterministic)")

    # ------------------------------------------------------------- convergence
    def run_convergence_suite(self, model: PhysicsModel, config: Mapping[str, Any],
                              levels: Iterable[float], *, key: str,
                              reduce_: Callable[[ModelResult], float | None]) -> dict[str, Any]:
        """Two or more resolutions, relative change between the two finest.

        `key` names the resolution variable in the report; `reduce_` extracts the
        scalar under test from a full ModelResult (the plan demands the *observable*,
        not merely 'the code ran', as the convergence target).
        """
        levels = [float(x) for x in levels]
        if len(levels) < 2:
            raise RunnerError("convergence suite needs >=2 resolution levels")
        out = []
        for lv in levels:
            cfg = {**config, "resolution": lv}
            res = self.run(model, cfg)
            out.append({"level": lv, "value": reduce_(res),
                        "runtime_ms": res.diagnostics["runtime_ms"]})
        vals = [o["value"] for o in out if o["value"] is not None]
        rel = None
        if len(vals) >= 2 and vals[-1]:
            rel = abs(vals[-1] - vals[-2]) / abs(vals[-1])
        tol = self.contract.data["numerics"]["tolerances"]["numerical_tolerance"]
        return {"levels": out, "max_relative_change": rel, "tolerance": tol,
                "pass": rel is not None and rel <= tol, "key": key}

    # ---------------------------------------------------------------- baselines
    @staticmethod
    def compare_baselines(result: ModelResult, baselines: Mapping[str, Mapping[str, float]]) -> dict[str, Any]:
        """Same inputs, same budget (plan 4.2.2). Returns gain % per baseline per metric."""
        cmp: dict[str, Any] = {}
        for bname, bvals in baselines.items():
            per = {}
            for metric, v in result.observables.items():
                if metric in bvals and bvals[metric] not in (None, 0):
                    per[metric] = round(100.0 * (v - bvals[metric]) / abs(bvals[metric]), 4)
            cmp[bname] = per
        return cmp

    # ---------------------------------------------------------------- artefacts
    def write_artifacts(self, result: ModelResult, out_dir: str | Path, *, name: str) -> dict[str, str]:
        out = Path(out_dir)
        out.mkdir(parents=True, exist_ok=True)
        payload = {
            "config_sha256": result.config_sha256, "model_id": result.model_id,
            "observables": result.observables, "series": result.series,
            "constraints": result.constraints, "balance": result.balance,
            "diagnostics": {**result.diagnostics, "contract_sha256": self.contract.sha256(),
                            "written_at_utc": utcnow()},
        }
        p = out / f"{name}.json"
        p.write_text(canonical_json(payload) + "\n", "utf-8")
        return {"raw": str(p), "raw_sha256": sha256_json(payload)}


def _num(v: Any) -> float | None:
    if v is None:
        return None
    try:
        f = float(v)
    except (TypeError, ValueError):
        return None
    return None if f != f or f in (float("inf"), float("-inf")) else f
