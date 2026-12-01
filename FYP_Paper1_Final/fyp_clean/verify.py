"""Recompute saved-ball family decisions and individual certificates."""

from pathlib import Path
import sys, json, hashlib, ast
import numpy as np
from flint import arb, ctx

R = Path(__file__).resolve().parent
sys.path.insert(0, str(R / "src"))
import higher_order, higher_order4
from online import decode, certify_update
from core import Contracts

ctx.dps = 40
checks = 0
families = 0
updates = 0
diagnostic_exceedances = 0
errors = []
for path in sorted((R / "results").glob("*.json")):
    if not path.name.startswith(("market_", "sim_", "order4_", "refinement_")):
        continue
    z = json.loads(path.read_text())
    if "error" in z:
        errors.append({"file": path.name, "error": z["error"]})
        continue
    E = [[arb(v["ball"]) for v in row] for row in z["E"]]
    e = [arb(v["ball"]) for v in z["e"]]
    eta = [arb(v["ball"]) for v in z["eta"]]
    Ee = [sum((v * w for v, w in zip(row, e)), arb(0)) for row in E]
    q = max((v / w).upper() for v, w in zip(Ee, e))
    ok = bool(q < 1 and all(v + w < x for v, w, x in zip(Ee, eta, e)))
    assert ok == z["certified"]
    checks += 1
    # Replay the complete construction from saved derivative enclosures, no integral recomputation.
    module = higher_order4 if z.get("order") == 4 else higher_order
    sequence = [decode(z["center_jets"])] + [decode(j) for j in z["box_jets"]]
    it = iter(sequence)
    original = module.jets
    module.jets = lambda *args, **kwargs: next(it)
    c = Contracts(np.array(z["K"]), np.array(z["T"]), np.array(z["r"]))
    try:
        r = module.certify(
            [v["mid"] for v in z["center"]],
            [v["mid"] for v in z["y"]],
            [v["mid"] for v in z["delta"]],
            c,
            z["model"],
            factor=z["factor"],
            subdivisions=z["subdivisions"],
        )
    finally:
        module.jets = original
    assert r["certified"] == z["certified"]
    checks += 1
    families += 1
for path in sorted((R / "results").glob("online_*.json")):
    z = json.loads(path.read_text())
    family = json.loads((R / "results" / z["family_file"]).read_text())
    for row in z["updates"]:
        new = certify_update(family, row["y"], z["output_jets"])
        assert new["certified"] == row["certificate"]["certified"]
        assert new["a"] == row["certificate"]["a"]
        checks += 2
        updates += 1
        diagnostic_exceedances += row.get("diagnostic_exceedances", 0) + row.get(
            "parameter_diagnostic_exceedances", 0
        )
for d in json.loads((R / "data/cboe_downloads.json").read_text()):
    assert (
        hashlib.sha256((R / "data" / d["file"]).read_bytes()).hexdigest() == d["sha256"]
    )
    checks += 1
out = dict(
    checks=checks,
    families_replayed=families,
    updates_replayed=updates,
    floating_diagnostic_exceedances=diagnostic_exceedances,
    recorded_errors=errors,
    scope="Full arithmetic construction replay from saved jets; not an independent recomputation of interval integrals or formal code verification.",
)
(R / "results/verification.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out))
