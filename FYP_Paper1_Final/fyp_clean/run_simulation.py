from pathlib import Path
import sys, json, time
import numpy as np
from flint import ctx

R = Path(__file__).resolve().parent
sys.path.insert(0, str(R / "src"))
from core import Contracts, fourier, DEFAULT
from higher_order import certify

ctx.dps = 40
# Locked finite design: six truths, two maturity profiles, three uncertainty widths.
truths = [
    [0.02, 0.03],
    [0.04, 0.04],
    [0.08, 0.06],
    [0.025, 0.08],
    [0.06, 0.025],
    [0.12, 0.10],
]
part = int(sys.argv[1]) if len(sys.argv) > 1 else 0
for index, a in enumerate(truths):
    if index % 2 != part:
        continue
    for mats in [[0.05, 0.1, 0.2], [0.25, 1.0, 2.0]]:
        c = Contracts.product([90.0, 100.0, 110.0], mats)
        y = fourier(a, c)
        for delta in [0.001, 0.01, 0.02]:
            tag = f"{index}_{mats[0]}_{delta}"
            path = R / "results" / f"sim_{tag}.json"
            if path.exists():
                continue
            attempts = []
            z = {}
            for sub, factor in [(1, 0.25), (2, 0.25), (2, 0.5)]:
                print("START", tag, sub, factor, flush=True)
                tic = time.perf_counter()
                try:
                    z = certify(
                        a,
                        y,
                        np.full(len(y), delta),
                        c,
                        DEFAULT,
                        factor=factor,
                        subdivisions=sub,
                    )
                except Exception as ex:
                    z = dict(
                        certified=False,
                        error=repr(ex),
                        seconds=time.perf_counter() - tic,
                    )
                attempts.append(
                    dict(
                        subdivisions=sub,
                        factor=factor,
                        certified=z["certified"],
                        q=z.get("q"),
                        margin=z.get("margin"),
                        error=z.get("error"),
                        seconds=z["seconds"],
                    )
                )
                if z["certified"]:
                    break
            z.update(
                truth=a,
                K=c.K.tolist(),
                T=c.T.tolist(),
                r=c.r.tolist(),
                quote_radius=delta,
                attempts=attempts,
            )
            path.write_text(json.dumps(z, indent=2))
            print("DONE", tag, z["certified"], z.get("q", {}).get("mid"), flush=True)
