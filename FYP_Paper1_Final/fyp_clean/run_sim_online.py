from pathlib import Path
import sys, json, time
import numpy as np
from flint import ctx

R = Path(__file__).resolve().parent
sys.path.insert(0, str(R / "src"))
from core import Contracts, fit_float, fourier
from online import certify_update

ctx.dps = 40
for path in sorted((R / "results").glob("sim_*.json")):
    z = json.loads(path.read_text())
    if not z["certified"]:
        continue
    dest = R / "results" / ("updates_" + path.name)
    if dest.exists():
        continue
    c = Contracts(np.array(z["K"]), np.array(z["T"]), np.array(z["r"]))
    out = dict(center_jets=z["center_jets"], box_jets=z["box_jets"])
    y = np.array([v["mid"] for v in z["y"]])
    delta = np.array([v["mid"] for v in z["delta"]])
    rng = np.random.default_rng(20261121)
    rows = []
    for i in range(25):
        yy = np.nextafter(
            y
            + delta
            * (
                rng.choice([-1.0, 1.0], len(y)) if i < 5 else rng.uniform(-1, 1, len(y))
            ),
            y,
        )
        tic = time.perf_counter()
        rr = certify_update(z, yy, out)
        elapsed = time.perf_counter() - tic
        ref = fit_float(yy, c, start=rr.get("a", z["truth"]), model=z["model"])
        row = dict(
            y=yy.tolist(),
            certificate=rr,
            reuse_seconds=elapsed,
            refit_a=ref.x.tolist(),
            refit_success=bool(ref.success),
        )
        if rr["certified"]:
            pb = np.array([v["mid"] for v in rr["parameter_error"]])
            ob = np.array([v["mid"] for v in rr["price_errors"]])
            err = abs(np.array(rr["prices"]) - fourier(ref.x, c, z["model"]))
            row.update(
                accepted=bool(max(pb) < 0.0002 and np.sqrt(np.mean(ob**2)) < 0.005),
                diagnostic_exceedances=int(
                    sum(err > ob) + sum(abs(np.array(rr["a"]) - ref.x) > pb)
                ),
                price_bound_rms=float(np.sqrt(np.mean(ob**2))),
            )
        rows.append(row)
    dest.write_text(
        json.dumps(
            dict(
                family_file=path.name,
                output_contracts="same contracts as calibration; no holdout claim",
                updates=rows,
            ),
            indent=2,
        )
    )
    print(path.name, sum(v.get("accepted", False) for v in rows), flush=True)
