from pathlib import Path
import sys, json, time
import pandas as pd
from flint import ctx

R = Path(__file__).resolve().parent
sys.path.insert(0, str(R / "src"))
from core import Contracts
from higher_order import certify

ctx.dps = 40
for name in ["spx_0921_1030", "spx_0921_1530", "spxw_0825_1545"]:
    df = pd.read_csv(R / "data" / f"{name}.csv")
    df = df[df.train]
    c = Contracts(df.K.to_numpy(), df["T"].to_numpy(), 0.0)
    old = json.loads(
        (R / "data/baseline_v4" / f"market_family_{name}_1.0.json").read_text()
    )
    fit = json.loads((R / "data/baseline_v4" / f"market_fit_{name}.json").read_text())[
        "fits"
    ][0]["best"]["a"]
    m = dict(k=fit[2], xi=fit[3], rho=fit[4])
    center = old.get("certificate", {}).get("center", fit[:2])
    for subdivisions, factor in [(1, 0.1), (1, 0.25), (2, 0.1), (2, 0.25), (4, 0.25)]:
        path = R / "results" / f"market_{name}_{subdivisions}_{factor}.json"
        if path.exists():
            if json.loads(path.read_text()).get("certified"):
                break
            continue
        print("START", name, subdivisions, factor, flush=True)
        tic = time.perf_counter()
        try:
            z = certify(
                center,
                df.mid.to_numpy(),
                (df.ask - df.bid).to_numpy() / 2,
                c,
                m,
                factor=factor,
                subdivisions=subdivisions,
            )
        except Exception as ex:
            z = dict(certified=False, error=repr(ex), seconds=time.perf_counter() - tic)
        z.update(
            surface=name, fraction=1.0, K=c.K.tolist(), T=c.T.tolist(), r=c.r.tolist()
        )
        path.write_text(json.dumps(z, indent=2))
        print(
            "DONE",
            name,
            subdivisions,
            factor,
            z["certified"],
            z.get("q", {}).get("mid"),
            [v["mid"] for v in z.get("margin", [])],
            z.get("error"),
            flush=True,
        )
        if z["certified"]:
            break
