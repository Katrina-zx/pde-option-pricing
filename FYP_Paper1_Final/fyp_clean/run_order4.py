from pathlib import Path
import sys, json, time
import numpy as np
from flint import ctx

R = Path(__file__).resolve().parent
sys.path.insert(0, str(R / "src"))
from core import Contracts, DEFAULT
from higher_order4 import certify

ctx.dps = 40
for i in [0, 1, 3, 4]:
    path = R / "results" / f"sim_{i}_0.05_0.02.json"
    z = json.loads(path.read_text())
    dest = R / "results" / f"order4_{i}.json"
    if dest.exists():
        continue
    c = Contracts(np.array(z["K"]), np.array(z["T"]), np.array(z["r"]))
    a = z["truth"]
    from core import fourier

    y = fourier(a, c)
    attempts = []
    for sub, factor in [(2, 0.25), (4, 0.25)]:
        print("START", i, sub, factor, flush=True)
        tic = time.perf_counter()
        try:
            o = certify(
                a, y, np.full(len(y), 0.02), c, DEFAULT, factor=factor, subdivisions=sub
            )
        except Exception as ex:
            o = dict(certified=False, error=repr(ex), seconds=time.perf_counter() - tic)
        attempts.append(
            dict(
                subdivisions=sub,
                factor=factor,
                certified=o["certified"],
                q=o.get("q"),
                margin=o.get("margin"),
                error=o.get("error"),
                seconds=o["seconds"],
            )
        )
        if o["certified"]:
            break
    o.update(
        source_case=path.name,
        K=c.K.tolist(),
        T=c.T.tolist(),
        r=c.r.tolist(),
        attempts=attempts,
    )
    dest.write_text(json.dumps(o, indent=2))
    print("DONE", i, o["certified"], o.get("q", {}).get("mid"), flush=True)
