"""Exploratory finite refinement of the last unresolved short-maturity case."""

from pathlib import Path
import sys, json, time
import numpy as np
from flint import ctx

R = Path(__file__).resolve().parent
sys.path.insert(0, str(R / "src"))
from core import Contracts, DEFAULT, fourier
import higher_order4
from higher_order4 import certify

higher_order4.WORKERS = 4


def main():
    ctx.dps = 40
    source = R / "results/sim_0_0.05_0.02.json"
    old = json.loads(source.read_text())
    c = Contracts(np.array(old["K"]), np.array(old["T"]), np.array(old["r"]))
    a = old["truth"]
    y = fourier(a, c)
    for sub, factor in [(8, 0.25), (8, 0.4)]:
        dest = R / "results" / f"refinement_0_{sub}_{factor}.json"
        if dest.exists():
            if json.loads(dest.read_text()).get("certified"):
                break
            continue
        print("START", sub, factor, flush=True)
        tic = time.perf_counter()
        try:
            z = certify(
                a, y, np.full(len(y), 0.02), c, DEFAULT, factor=factor, subdivisions=sub
            )
        except Exception as ex:
            z = dict(certified=False, error=repr(ex), seconds=time.perf_counter() - tic)
        z.update(
            source_case=source.name, K=c.K.tolist(), T=c.T.tolist(), r=c.r.tolist()
        )
        dest.write_text(json.dumps(z, indent=2))
        print(
            "DONE",
            sub,
            factor,
            z["certified"],
            z.get("q", {}).get("mid"),
            [v["mid"] for v in z.get("margin", [])],
            flush=True,
        )
        if z["certified"]:
            break


if __name__ == "__main__":
    main()
