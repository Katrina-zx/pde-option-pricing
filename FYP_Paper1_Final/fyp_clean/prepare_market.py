"""Official Cboe sample extraction, transparent fixed filtering and train-only parity."""

from pathlib import Path
import pandas as pd, numpy as np, json, zipfile, io, hashlib
from scipy.optimize import lsq_linear

R = Path(__file__).resolve().parent
D = R / "data"
protocol = {
    "source": "Official public Cboe sample downloads 215 and 217",
    "surfaces": [
        "2023-08-25 15:45 SPXW",
        "2023-09-21 10:30 SPX",
        "2023-09-21 15:30 SPX",
    ],
    "filter": "positive bid; ask>=bid; call and put paired; strike/observed spot in [0.90,1.10]; 14<=calendar days<=220; at least 13 paired strikes per expiry",
    "expiry_selection": "nearest distinct eligible expiries to 30,90,180 days",
    "strike_selection": "up to 21 equally spaced ranks of sorted eligible paired strikes per expiry",
    "split": "selected strike rank even train, odd evaluation; pairing/quality filtering precedes split but parity estimation and fit use training pairs only",
    "carry": "weighted affine put-call parity C-P=A-dK estimated per expiry using training pairs; bounds A/spot in [0.8,1.2], d in [0.85,1.02]",
    "time": "ACT/365 exact timestamp difference; PM maturity 16:00 ET; AM maturity modeled at 09:30 ET (SOQ is not a single synchronized time, approximation disclosed)",
    "normalization": "F=A/d; K_norm=100K/F; price_norm=100 price/A; r=0; deterministic carry treated as fixed estimated input, not uncertainty-certified",
    "independence": "3 snapshots across 2 dates; intraday snapshots are dependent; no time-series forecasting claim",
}
(R / "protocol_market.json").write_text(json.dumps(protocol, indent=2))
with zipfile.ZipFile(D / "cboe_sample_217.zip") as z:
    raw = pd.read_csv(
        io.BytesIO(z.read("UnderlyingOptionsEODCalcs_2023-08-25_cgi_or_historical.csv"))
    )
    eod = raw[raw.root == "SPXW"].copy()
    eod["timestamp"] = pd.Timestamp("2023-08-25 15:45")
    eod["bid"] = eod.bid_1545
    eod["ask"] = eod.ask_1545
    eod["spot"] = eod.active_underlying_price_1545
    eod["settlement"] = "16:00"
with zipfile.ZipFile(D / "cboe_sample_215.zip") as z:
    name = [n for n in z.namelist() if "3600sec_calcs_2023" in n][0]
    with zipfile.ZipFile(io.BytesIO(z.read(name))) as zz:
        name = [n for n in zz.namelist() if n.endswith(".csv")][0]
        rawi = pd.read_csv(io.BytesIO(zz.read(name)))
    intr = rawi[(rawi.underlying_symbol == "^SPX") & (rawi.root == "SPX")].copy()
    intr["timestamp"] = pd.to_datetime(intr.quote_datetime)
    intr["spot"] = intr.active_underlying_price
    intr["settlement"] = "09:30"
surfaces = [
    ("spxw_0825_1545", eod),
    ("spx_0921_1030", intr[intr.timestamp == pd.Timestamp("2023-09-21 10:30")].copy()),
    ("spx_0921_1530", intr[intr.timestamp == pd.Timestamp("2023-09-21 15:30")].copy()),
]
audit = []
for name, d in surfaces:
    nraw = len(d)
    timestamp = d.timestamp.iloc[0]
    settlement = d.settlement.iloc[0]
    d["expiry"] = pd.to_datetime(d.expiration)
    d["days"] = (d.expiry - timestamp.normalize()).dt.days
    d = d[
        (d.bid > 0)
        & (d.ask >= d.bid)
        & (d.strike / d.spot >= 0.9)
        & (d.strike / d.spot <= 1.1)
        & (d.days >= 14)
        & (d.days <= 220)
    ]
    pairs = d.pivot(
        index=["expiry", "strike"], columns="option_type", values=["bid", "ask", "spot"]
    ).dropna()
    frames = []
    for expiry, df in pairs.groupby(level="expiry"):
        if len(df) < 13:
            continue
        ff = df.reset_index()
        ff.columns = ["_".join(t).strip("_") for t in ff.columns]
        frames.append((expiry, ff))
    chosen = []
    for target in [30, 90, 180]:
        choices = [
            (abs((e - timestamp.normalize()).days - target), e, ff)
            for e, ff in frames
            if e not in [e for e, ff in chosen]
        ]
        if choices:
            _, e, ff = min(choices, key=lambda t: t[0])
            chosen.append((e, ff))
    out = []
    parity = []
    for e, ff in chosen:
        ff = ff.sort_values("strike")
        idx = np.unique(
            np.round(np.linspace(0, len(ff) - 1, min(21, len(ff)))).astype(int)
        )
        ff = ff.iloc[idx].copy()
        ff["train"] = np.arange(len(ff)) % 2 == 0
        K = ff.strike.to_numpy()
        S = float(np.median(ff.spot_C))
        cp = ((ff.bid_C + ff.ask_C - ff.bid_P - ff.ask_P) / 2).to_numpy()
        width = (ff.ask_C - ff.bid_C + ff.ask_P - ff.bid_P).to_numpy()
        mask = ff.train.to_numpy()
        X = np.c_[np.ones(sum(mask)), -K[mask] / S]
        w = 1 / np.maximum(width[mask], 0.05)
        f = lsq_linear(
            X * w[:, None], cp[mask] / S * w, bounds=([0.8, 0.85], [1.2, 1.02])
        )
        A = f.x[0] * S
        discount = f.x[1]
        forward = A / discount
        T = ((e + pd.Timedelta(settlement + ":00")) - timestamp).total_seconds() / (
            365 * 24 * 3600
        )
        for j, row in enumerate(ff.itertuples()):
            out.append(
                {
                    "surface": name,
                    "timestamp": str(timestamp),
                    "expiration": str(e.date()),
                    "strike": float(K[j]),
                    "train": bool(mask[j]),
                    "spot_filter": S,
                    "forward": forward,
                    "discount": discount,
                    "A": A,
                    "T": T,
                    "K": 100 * K[j] / forward,
                    "bid": 100 * row.bid_P / A,
                    "ask": 100 * row.ask_P / A,
                    "mid": 50 * (row.bid_P + row.ask_P) / A,
                    "call_bid_raw": row.bid_C,
                    "call_ask_raw": row.ask_C,
                    "put_bid_raw": row.bid_P,
                    "put_ask_raw": row.ask_P,
                }
            )
        parity.append(
            {
                "expiration": str(e.date()),
                "forward": forward,
                "discount": discount,
                "parity_train_rms_raw": float(
                    np.sqrt(np.mean((A - discount * K[mask] - cp[mask]) ** 2))
                ),
                "parity_holdout_rms_raw": float(
                    np.sqrt(np.mean((A - discount * K[~mask] - cp[~mask]) ** 2))
                ),
                "bound_active": f.active_mask.tolist(),
            }
        )
    pd.DataFrame(out).to_csv(D / (name + ".csv"), index=False)
    audit.append(
        {
            "surface": name,
            "raw_rows": nraw,
            "selected_put_quotes": len(out),
            "n_train": sum(x["train"] for x in out),
            "n_holdout": sum(not x["train"] for x in out),
            "parity": parity,
        }
    )
    print(name, audit[-1], flush=True)
(D / "market_audit.json").write_text(json.dumps(audit, indent=2))
