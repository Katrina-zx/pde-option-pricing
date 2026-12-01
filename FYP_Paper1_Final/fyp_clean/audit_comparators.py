"""Treat numerical refits as approximate; enclose BOTH comparison errors."""

from pathlib import Path
import sys, json
import numpy as np
from flint import ctx, arb

R = Path(__file__).resolve().parent
sys.path.insert(0, str(R / "src"))
from online import certify_update, decode
from interval_utils import upper, D, dot
from validated_fourier import price_ball
from core import Contracts, fourier

ctx.dps = 40
allrows = []
spots = []
for path in sorted((R / "results").glob("updates_sim_*.json")):
    data = json.loads(path.read_text())
    family = json.loads((R / "results" / data["family_file"]).read_text())
    out = dict(center_jets=family["center_jets"], box_jets=family["box_jets"])
    c = Contracts(np.array(family["K"]), np.array(family["T"]), np.array(family["r"]))
    bad_spotted = False
    for ix, row in enumerate(data["updates"]):
        z = row["certificate"]
        ref = row["refit_a"]
        fp = fourier(ref, c, family["model"])
        rz = certify_update(family, row["y"], out, candidate=ref, returned_prices=fp)
        assert rz["certified"]
        param_gap = abs(np.array(z["a"]) - ref)
        param_sum = np.array([v["mid"] for v in z["parameter_error"]]) + np.array(
            [v["mid"] for v in rz["parameter_error"]]
        )
        price_gap = abs(np.array(z["prices"]) - fp)
        price_sum = np.array([v["mid"] for v in z["price_errors"]]) + np.array(
            [v["mid"] for v in rz["price_errors"]]
        )
        violations = int(sum(param_gap > param_sum) + sum(price_gap > price_sum))
        allrows.append(
            dict(
                family=data["family_file"],
                index=ix,
                original_exceedances=row["diagnostic_exceedances"],
                two_sided_exceedances=violations,
                reference_parameter_bounds=rz["parameter_error"],
                reference_price_bounds=rz["price_errors"],
            )
        )
        if row["diagnostic_exceedances"] and not bad_spotted:
            bad_spotted = True
            # Independent of the saved Taylor remainder: integrate at the actual reference point.
            jp = []
            for K, T, r in zip(c.K, c.T, c.r):
                jp.append(
                    [
                        price_ball(
                            ref,
                            K,
                            T,
                            r,
                            family["model"],
                            orders=o,
                            tol="1e-13",
                            integration_tol="1e-15",
                        )[0]
                        for o in [(0, 0), (1, 0), (0, 1)]
                    ]
                )
            Rm = [[arb(v["ball"]) for v in rr] for rr in family["R"]]
            E = [[arb(v["ball"]) for v in rr] for rr in family["E"]]
            g = [
                sum(
                    (
                        (p[0] - arb(float(y))) * dot(rr, p[1:])
                        for p, y in zip(jp, row["y"])
                    ),
                    arb(0),
                )
                for rr in Rm
            ]
            res = list(map(upper, g))
            det = (1 - E[0][0]) * (1 - E[1][1]) - E[0][1] * E[1][0]
            ez = [
                ((1 - E[1][1]) * res[0] + E[0][1] * res[1]) / det,
                (E[1][0] * res[0] + (1 - E[0][0]) * res[1]) / det,
            ]
            boxes = [decode(j) for j in family["box_jets"]]
            pe = []
            for i, p in enumerate(jp):
                L = [max(upper(D(tile[i], k)) for tile in boxes) for k in range(2)]
                pe.append(upper(arb(float(fp[i])) - p[0]) + dot(L, ez))
            # Arb comparisons include exported bound rounding. Float differences are enclosed as Arb.
            badp = sum(
                not abs(arb(float(a)) - arb(float(b))) <= arb(v["ball"]) + e
                for a, b, v, e in zip(z["a"], ref, z["parameter_error"], ez)
            )
            badprice = sum(
                not abs(arb(float(a)) - arb(float(b))) <= arb(v["ball"]) + e
                for a, b, v, e in zip(z["prices"], fp, z["price_errors"], pe)
            )
            spots.append(
                dict(
                    family=data["family_file"],
                    index=ix,
                    direct_parameter_error=[str(v) for v in ez],
                    direct_two_sided_exceedances=int(badp + badprice),
                )
            )
            print("SPOT", data["family_file"], badp + badprice, flush=True)
result = dict(
    initial_exceedances=sum(v["original_exceedances"] for v in allrows),
    two_sided_exceedances=sum(v["two_sided_exceedances"] for v in allrows),
    direct_spot_exceedances=sum(v["direct_two_sided_exceedances"] for v in spots),
    updates=len(allrows),
    direct_spots=spots,
    comparisons=allrows,
    scope="Initial floating refits were not exact benchmarks. Bounds for both approximations are required. Direct spots recompute Fourier integrals at reference candidates, rather than using saved Taylor jets.",
)
(R / "results/comparator_audit.json").write_text(json.dumps(result, indent=2))
print(
    {k: v for k, v in result.items() if k not in ["comparisons", "direct_spots"]},
    flush=True,
)
