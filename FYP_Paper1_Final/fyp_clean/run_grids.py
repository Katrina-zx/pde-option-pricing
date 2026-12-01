from pathlib import Path
import sys, json, time
import numpy as np
from flint import arb, ctx

R = Path(__file__).resolve().parent
sys.path.insert(0, str(R / "src"))
from core import Contracts
from nonuniform_pde import PDE, Grid
from dataclasses import asdict

ctx.dps = 40
rows = []
for path in sorted((R / "results").glob("online_*.json")):
    z = json.loads(path.read_text())
    import pandas as pd

    df = pd.read_csv(R / "data" / (z["surface"] + ".csv"))
    df = df[~df.train]
    c = Contracts(df.K.to_numpy(), df["T"].to_numpy(), 0.0)
    fam = json.loads((R / "results" / z["family_file"]).read_text())
    for ix in [0, 1]:
        rr = z["updates"][ix]["certificate"]
        a = rr["a"]
        hist = []
        accepted = False
        for g in [Grid(64, 32, 48), Grid(128, 64, 96), Grid(192, 96, 144)]:
            tic = time.perf_counter()
            p = PDE(c, g, fam["model"]).price(a)
            bounds = [
                (abs(arb(float(x)) - arb(y)) + arb(v["ball"])).upper()
                for x, y, v in zip(p, rr["prices"], rr["price_errors"])
            ]
            rms = (sum((v * v for v in bounds), arb(0)) / len(bounds)).sqrt()
            accepted = bool(rms < arb(".005"))
            hist.append(
                dict(
                    grid=asdict(g),
                    cost_proxy=g.nx * g.nv * g.nt,
                    accepted=accepted,
                    price_bound_rms=str(rms),
                    price_bound_rms_upper=float(rms.upper()),
                    seconds=time.perf_counter() - tic,
                )
            )
            if accepted:
                break
        rows.append(
            dict(surface=z["surface"], update=ix, accepted=accepted, history=hist)
        )
        print(z["surface"], ix, accepted, hist[-1]["price_bound_rms_upper"], flush=True)
(R / "results" / "grids.json").write_text(json.dumps(rows, indent=2))
