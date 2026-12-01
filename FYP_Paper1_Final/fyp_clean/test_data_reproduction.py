from pathlib import Path
import tempfile, shutil, subprocess, sys, hashlib, json
import pandas as pd

R = Path(__file__).resolve().parent
with tempfile.TemporaryDirectory(prefix="fyp_data_check_") as temp:
    q = Path(temp)
    (q / "data").mkdir()
    shutil.copy2(R / "prepare_market.py", q / "prepare_market.py")
    for name in ["cboe_sample_215.zip", "cboe_sample_217.zip"]:
        shutil.copy2(R / "data" / name, q / "data" / name)
    subprocess.run(
        [sys.executable, str(q / "prepare_market.py")],
        check=True,
        stdout=subprocess.DEVNULL,
    )
    rows = []
    for p in sorted((R / "data").glob("spx*.csv")):
        expected = hashlib.sha256(p.read_bytes()).hexdigest()
        actual = hashlib.sha256((q / "data" / p.name).read_bytes()).hexdigest()
        pd.testing.assert_frame_equal(
            pd.read_csv(p),
            pd.read_csv(q / "data" / p.name),
            check_exact=False,
            rtol=1e-11,
            atol=1e-12,
        )
        rows.append(dict(file=p.name, sha256=actual, identical=actual == expected))
    (R / "logs/data_reproduction.json").write_text(json.dumps(rows, indent=2))
    print(
        "All three curated snapshots reproduced; byte-identical:",
        all(v["identical"] for v in rows),
    )
