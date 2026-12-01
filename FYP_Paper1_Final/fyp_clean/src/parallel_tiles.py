"""Process-isolated, resumable evaluation of independent interval tiles."""

from pathlib import Path
import hashlib, json, ast, os
from concurrent.futures import ProcessPoolExecutor
from flint import arb, ctx
from core import Contracts
from interval_utils import jets, export


def _job(task):
    ctx.prec = task["prec"]
    key = hashlib.sha256(json.dumps(task, sort_keys=True).encode()).hexdigest()
    cache = Path(task["cache"])
    cache.mkdir(parents=True, exist_ok=True)
    path = cache / (key + ".json")
    if path.exists():
        return json.loads(path.read_text())
    c = Contracts(task["K"], task["T"], task["r"])
    result = jets(
        [arb(x) for x in task["box"]], c, task["model"], task["degree"], task["tol"]
    )
    encoded = [{str(o): export(v) for o, v in p.items()} for p in result]
    temp = path.with_suffix(f".{os.getpid()}.tmp")
    temp.write_text(json.dumps(encoded))
    temp.replace(path)
    return encoded


def compute_tiles(boxes, c, model, degree, tol, workers=1):
    if workers == 1:
        return [jets(box, c, model, degree, tol) for box in boxes]
    root = Path(__file__).resolve().parents[1]
    source_hash = hashlib.sha256(
        (root / "src/validated_fourier.py").read_bytes()
        + (root / "src/interval_utils.py").read_bytes()
    ).hexdigest()
    import flint

    tasks = [
        dict(
            box=[export(v)["ball"] for v in box],
            K=c.K.tolist(),
            T=c.T.tolist(),
            r=c.r.tolist(),
            model=model,
            degree=degree,
            tol=tol,
            prec=ctx.prec,
            cache=str(root / "cache/tiles"),
            source_hash=source_hash,
            flint_version=flint.__version__,
        )
        for box in boxes
    ]
    results = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, encoded in enumerate(pool.map(_job, tasks), 1):
            results.append(
                [
                    {ast.literal_eval(o): arb(v["ball"]) for o, v in p.items()}
                    for p in encoded
                ]
            )
            print(f"TILES {i}/{len(tasks)}", flush=True)
    return results
