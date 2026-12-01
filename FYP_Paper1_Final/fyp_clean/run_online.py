from pathlib import Path
import sys, json, time
import numpy as np, pandas as pd
from flint import ctx

R = Path(__file__).resolve().parent
sys.path.insert(0, str(R / "src"))
from core import Contracts, fit_float, fourier
from online import prepare_output, certify_update

ctx.dps = 40
for surface in ["spx_0921_1030", "spx_0921_1530", "spxw_0825_1545"]:
    cases = [
        (p, json.loads(p.read_text()))
        for p in sorted((R / "results").glob(f"market_{surface}_*.json"))
    ]
    cases = [(p, z) for p, z in cases if z["certified"]]
    if not cases:
        continue
    path, z = cases[0]
    dest = R / "results" / f"online_{surface}.json"
    if dest.exists():
        continue
    print("START", surface, flush=True)
    df = pd.read_csv(R / "data" / f"{surface}.csv")
    mask = df.train.to_numpy()
    c = Contracts(df.K.to_numpy(), df["T"].to_numpy(), 0.0)
    tr = c.subset(mask)
    ho = c.subset(~mask)
    tic = time.perf_counter()
    out = prepare_output(z, ho)
    offline = time.perf_counter() - tic
    y = np.array([v["mid"] for v in z["y"]])
    delta = np.array([v["mid"] for v in z["delta"]])
    rng = np.random.default_rng(20261121)
    rows = []
    for i in range(100):
        signs = (
            rng.choice([-1.0, 1.0], len(y)) if i < 20 else rng.uniform(-1, 1, len(y))
        )
        yy = y + delta * signs
        yy = np.nextafter(yy, y)
        tic = time.perf_counter()
        rr = certify_update(z, yy, out)
        reuse_s = time.perf_counter() - tic
        tic = time.perf_counter()
        ref = fit_float(
            yy, tr, start=rr.get("a", [v["mid"] for v in z["center"]]), model=z["model"]
        )
        refit_s = time.perf_counter() - tic
        observed_param = (
            float(np.max(abs(np.array(rr["a"]) - ref.x))) if rr["certified"] else None
        )
        row = dict(
            y=yy.tolist(),
            certificate=rr,
            reuse_seconds=reuse_s,
            refit_seconds=refit_s,
            refit_a=ref.x.tolist(),
            refit_success=bool(ref.success),
            observed_parameter_difference=observed_param,
        )
        if rr["certified"]:
            bound = np.array([v["mid"] for v in rr["price_errors"]])
            refprices = fourier(ref.x, ho, z["model"])
            observed = np.abs(np.array(rr["prices"]) - refprices)
            row.update(
                accepted=bool(
                    max(v["mid"] for v in rr["parameter_error"]) < 0.0002
                    and np.sqrt(np.mean(bound**2)) < 0.005
                ),
                price_bound_rms=float(np.sqrt(np.mean(bound**2))),
                observed_price_error_rms=float(np.sqrt(np.mean(observed**2))),
                diagnostic_exceedances=int(sum(observed > bound)),
                parameter_diagnostic_exceedances=int(
                    sum(
                        abs(np.array(rr["a"]) - ref.x)
                        > np.array([v["mid"] for v in rr["parameter_error"]])
                    )
                ),
            )
        rows.append(row)
    result = dict(
        surface=surface,
        family_file=path.name,
        output_jets=out,
        offline_seconds=offline,
        updates=rows,
        scope="Full observed half-spread; fixed nuisance/carry; parameter tolerance 2e-4 and price RMS tolerance .005; floating refits are diagnostics.",
    )
    dest.write_text(json.dumps(result, indent=2))
    print(
        "DONE",
        surface,
        sum(x.get("accepted", False) for x in rows),
        "max_price_bound",
        max(x.get("price_bound_rms", 0) for x in rows),
        flush=True,
    )
