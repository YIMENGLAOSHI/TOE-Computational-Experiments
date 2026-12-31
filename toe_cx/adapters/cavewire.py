"""cavewire adapter (L5 engineering-constraint plugin): cave tether composite rope.

Formulas and constants transcribed from upstream tools/tether_physics.py
(50 m tether, J1 drop ratio <= 10 %, J2 433 MHz RSSI >= -80 dBm, J3 mass <= 3 kg,
J4 break force >= 50 N). Per plan 2.3 the parameters are *constants in upstream code*, so
this adapter moves them into a declared, provenance-tagged table instead of leaving them
inline: everything marked assumed cannot support an engineering claim until measured.

It supplies a *feasibility region*, not a TOE physics mechanism (plan 三: 仅作为工程约束插件).
"""

from __future__ import annotations

import math

UPSTREAM_REPO = "YIMENGLAOSHI/cavewire"
UPSTREAM_FILE = "tools/tether_physics.py"
# T1: 上游引用必须是**不可变 commit SHA**。此前为 `main@日期` 标签——同名分支会继续前进，
# 于是"已固定快照"只是措辞：同一份适配器声明会随上游新提交指向不同代码，
# 历史实验无法长期复现。日期保留为注释性元数据，不再充当身份。
UPSTREAM_COMMIT = "a2af21ec3a9fc1f506c451f22c0455d9f92ed4d9"
UPSTREAM_COMMIT_DATE = "2026-12-25T13:45:50Z"
UPSTREAM_FILE_BLOBS = {
    "tools/tether_physics.py": "1b0699256c20b3b3556ffbdc4d55ac24e046298f"
}
UPSTREAM_PIN = UPSTREAM_COMMIT

#: name: (value, unit, provenance, note)
PARAMS = {
    "rho_cu": (1.68e-8, "ohm*m", "literature", "copper resistivity at 20 C - temperature not modelled"),
    "rho_cu_mass": (8960.0, "kg/m^3", "literature", ""),
    "sigma_cu": (70e6, "Pa", "literature", "soft copper, conservative"),
    "sigma_kevlar": (3.0e9, "Pa", "assumed", "Kevlar 29 nominal - needs sampled-cord confirmation"),
    "rho_kevlar": (1440.0, "kg/m^3", "literature", ""),
    "safety_factor": (5.0, "-", "assumed", "covers knots, splices, fatigue, ageing only nominally"),
    "v_bus": (24.0, "V", "assumed", "no source regulation / load feedback modelled"),
    "p_load": (5.0, "W", "assumed", "current taken as P/V"),
    "insul_kg_per_m": (0.012, "kg/m", "assumed", "jacket+insulation - must be replaced by weigh-in"),
    "kevlar_area_mm2": (0.5, "mm^2", "assumed", "nominal strength member"),
    "pl0_db": (40.0, "dB", "assumed", "free-space approximation at d0=1 m, 433 MHz"),
    "n_path": (3.0, "-", "assumed", "cave multipath exponent, range 2.5-3.5"),
    "d0": (1.0, "m", "defined", ""),
    "p_tx_dbm": (20.0, "dBm", "assumed", "conservative EIRP"),
    "g_ant_dbi": (0.0, "dBi", "assumed", ""),
}
JUDGES = {"J1_drop_ratio_max": 0.10, "J2_rssi_min_dbm": -80.0,
          "J3_mass_max_kg": 3.0, "J4_break_min_n": 50.0}
AWG_AREA = {"26": 0.128, "24": 0.205, "22": 0.326, "20": 0.519, "18": 0.823,
            "16": 1.31, "14": 2.08, "12": 3.31}
COAX_DB_PER_100M = {2.4e9: 66.0, 900e6: 41.0, 433e6: 29.0, 150e6: 16.0}


def cavewire_provenance() -> dict:
    return {"upstream_repo": UPSTREAM_REPO, "upstream_file": UPSTREAM_FILE,
            "pinned": UPSTREAM_PIN, "pin_kind": "immutable_commit",
             "commit_sha": UPSTREAM_COMMIT, "commit_date": UPSTREAM_COMMIT_DATE,
             "file_blob_sha1": dict(UPSTREAM_FILE_BLOBS), "path": "reference_reimplementation",
            "assumed_parameters": sorted(k for k, v in PARAMS.items() if v[2] == "assumed")}


def copper_resistance(length_m: float, area_mm2: float) -> float:
    """R = rho * L / A, with A given in mm^2. Upstream keeps the round trip as 2*L."""
    return PARAMS["rho_cu"][0] * 2.0 * length_m / (area_mm2 * 1e-6)


def voltage_drop_ratio(length_m: float, area_mm2: float, p_load: float = None,
                       v_bus: float = None) -> float:
    i = (p_load or PARAMS["p_load"][0]) / (v_bus or PARAMS["v_bus"][0])
    return copper_resistance(length_m, area_mm2) * i / (v_bus or PARAMS["v_bus"][0])


def tether_mass_kg(length_m: float, area_mm2: float, kevlar_mm2: float = None) -> float:
    kv = kevlar_mm2 or PARAMS["kevlar_area_mm2"][0]
    copper = PARAMS["rho_cu_mass"][0] * area_mm2 * 1e-6 * length_m
    aramid = PARAMS["rho_kevlar"][0] * kv * 1e-6 * length_m
    return copper + aramid + PARAMS["insul_kg_per_m"][0] * length_m


def break_force_n(area_mm2: float, kevlar_mm2: float = None) -> float:
    kv = kevlar_mm2 or PARAMS["kevlar_area_mm2"][0]
    cu = area_mm2 * 1e-6 * PARAMS["sigma_cu"][0] / PARAMS["safety_factor"][0]
    ke = kv * 1e-6 * PARAMS["sigma_kevlar"][0] / PARAMS["safety_factor"][0]
    return cu + ke


def coax_loss_db(length_m: float, freq_hz: float) -> float:
    lo = min(COAX_DB_PER_100M, key=lambda f: abs(f - freq_hz))
    return COAX_DB_PER_100M[lo] * length_m / 100.0


def rssi_dbm(length_m: float, freq_hz: float, d_m: float = 50.0, coax: bool = False) -> float:
    pl = PARAMS["pl0_db"][0] + 10.0 * PARAMS["n_path"][0] * math.log10(max(d_m, 1e-9)
                                                                        / PARAMS["d0"][0])
    return (PARAMS["p_tx_dbm"][0] + 2 * PARAMS["g_ant_dbi"][0] - pl
            - (coax_loss_db(length_m, freq_hz) if coax else 0.0))


def check_judges(length_m: float = 50.0, area_mm2: float = 1.31, freq_hz: float = 433e6,
                 coax: bool = False) -> dict:
    """Feasibility region for the pre-registered 50 m tether case."""
    vals = {"J1_drop_ratio": voltage_drop_ratio(length_m, area_mm2),
            "J2_rssi_dbm": rssi_dbm(length_m, freq_hz, d_m=length_m, coax=coax),
            "J3_mass_kg": tether_mass_kg(length_m, area_mm2),
            "J4_break_n": break_force_n(area_mm2)}
    return {"length_m": length_m, "area_mm2": area_mm2, "freq_hz": freq_hz, "coax": coax,
            "values": {k: round(v, 6) for k, v in vals.items()},
            "pass": (vals["J1_drop_ratio"] <= JUDGES["J1_drop_ratio_max"]
                      and vals["J2_rssi_dbm"] >= JUDGES["J2_rssi_min_dbm"]
                      and vals["J3_mass_kg"] <= JUDGES["J3_mass_max_kg"]
                      and vals["J4_break_n"] >= JUDGES["J4_break_min_n"]),
            "negative_controls": {
                "2450_mhz_over_long_coax": rssi_dbm(length_m, 2.4e9, d_m=length_m, coax=True),
                "hair_thin_conductor": voltage_drop_ratio(length_m, AWG_AREA["26"]),
            },
            "provenance": cavewire_provenance()}


class CavewireTetherReference:
    """Bundles the constraint model behind the observable vocabulary of the runner.

    Not PhysicsModel: there is no state evolution here. Plan 三 assigns cavewire the role
    "engineering constraint plugin", so it contributes constraints, not rhs().
    """

    model_id = "cavewire.tether_feasibility.reference"
    provenance = "reference_reimplementation"

    def observables(self, length_m=50.0, area_mm2=1.31, freq_hz=433e6, coax=False):
        c = check_judges(length_m, area_mm2, freq_hz, coax)
        return {"drop_ratio": c["values"]["J1_drop_ratio"], "rssi_dbm": c["values"]["J2_rssi_dbm"],
                "mass_kg": c["values"]["J3_mass_kg"], "break_n": c["values"]["J4_break_n"]}

    def constraints(self, length_m=50.0, area_mm2=1.31, freq_hz=433e6, coax=False):
        """Violation magnitude per judge; 0.0 means inside the feasible region."""
        v = self.observables(length_m, area_mm2, freq_hz, coax)
        return {"J1_drop": max(0.0, v["drop_ratio"] - JUDGES["J1_drop_ratio_max"]),
                "J2_rssi": max(0.0, JUDGES["J2_rssi_min_dbm"] - v["rssi_dbm"]),
                "J3_mass": max(0.0, v["mass_kg"] - JUDGES["J3_mass_max_kg"]),
                "J4_break": max(0.0, JUDGES["J4_break_min_n"] - v["break_n"]),
                "note": "all assumptions above are uncalibrated; upgrade to measured only after "
                        "weigh-in, pull test and temperature logging (plan 2.3 next step)"}
