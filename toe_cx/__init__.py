"""TOE-Computational-Experiments SDK.

Layer discipline (plan 5.x / L1-L5):
  contract   -> what an experiment claims to do, frozen before it runs
  model      -> PhysicsModel interface (state / rhs / observables / constraints)
  runner     -> ExperimentRunner: execution, convergence suite, artifacts
  evidence   -> EvidenceAdapter: claim binding, five-state verdicts, ledgers
  gatekeeper -> H10-style five-dimension admission gate (blocks false green)

Core is standard-library only. Domain solvers may depend on numpy/scipy/mujoco;
adapters must declare that and pin versions into the contract.
"""

from .hashing import sha256_file, sha256_json, sha256_text, canonical_json
from .model import PhysicsModel, ModelResult
from .contract import Contract, build_contract, load_contract, ContractError
from .evidence import EvidenceAdapter, Verdict, State, Classification, FailureType
from .runner import ExperimentRunner, RunnerError

__version__ = "0.1.0"
__all__ = [
    "sha256_file", "sha256_json", "sha256_text", "canonical_json",
    "PhysicsModel", "ModelResult", "Contract", "build_contract", "load_contract",
    "ContractError", "EvidenceAdapter", "Verdict", "State", "Classification",
    "FailureType", "ExperimentRunner", "RunnerError", "__version__",
]
