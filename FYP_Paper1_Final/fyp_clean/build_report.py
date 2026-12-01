from pathlib import Path
import json, statistics
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = Path(__file__).resolve().parent
read = lambda p: json.loads(p.read_text())
sims = [(p, read(p)) for p in sorted((R / "results").glob("sim_*.json"))]
rescue = [
    (p, read(p))
    for pattern in ["order4_*.json", "refinement_*.json"]
    for p in sorted((R / "results").glob(pattern))
]
market = [(p, read(p)) for p in sorted((R / "results").glob("market_*.json"))]
online = [read(p) for p in sorted((R / "results").glob("online_*.json"))]
su = [
    v
    for p in sorted((R / "results").glob("updates_sim_*.json"))
    for v in read(p)["updates"]
]
mu = [v for z in online for v in z["updates"]]
grids = read(R / "results/grids.json")
audit = read(R / "results/comparator_audit.json")
verification = read(R / "results/verification.json")
basepass = sum(z["certified"] for p, z in sims)
rescued = {z["source_case"] for p, z in rescue if z["certified"]}
finalpass = basepass + len(rescued)
fig, ax = plt.subplots(1, 2, figsize=(10, 3.7), layout="constrained")
for k, z in enumerate(online):
    a = np.sort([v["price_bound_rms"] for v in z["updates"]])
    ax[0].plot(
        np.arange(1, len(a) + 1),
        a,
        label=z["surface"].replace("spx_", "").replace("spxw_", ""),
    )
ax[0].axhline(0.005, c="black", ls="--", lw=1, label="tolerance")
ax[0].set(
    yscale="log",
    xlabel="Sorted update rank",
    ylabel="Certified held-out RMS error bound",
)
ax[0].legend(fontsize=7)
ax[0].grid(alpha=0.2)
mat = np.zeros((6, 6))
for p, z in sims:
    parts = p.stem.split("_")
    i = int(parts[1])
    j = (0 if float(parts[2]) == 0.05 else 3) + [0.001, 0.01, 0.02].index(
        float(parts[3])
    )
    mat[i, j] = 2 if p.name in rescued else int(z["certified"])
from matplotlib.colors import ListedColormap

ax[1].imshow(
    mat,
    cmap=ListedColormap(["#d7dde3", "#237b86", "#dcac41"]),
    vmin=0,
    vmax=2,
    aspect="auto",
)
for i in range(6):
    for j in range(6):
        ax[1].text(
            j,
            i,
            ["U", "P", "R"][int(mat[i, j])],
            ha="center",
            va="center",
            color="white" if mat[i, j] == 1 else "#172838",
        )
ax[1].set_xticks(
    range(6),
    ["S/.001", "S/.01", "S/.02", "L/.001", "L/.01", "L/.02"],
    rotation=35,
    ha="right",
)
ax[1].set_yticks(range(6), [str(i) for i in range(6)])
ax[1].set(
    ylabel="Truth-vector index", title="P: primary pass; R: rescue; U: unresolved"
)
fig.savefig(R / "paper/results.png", dpi=180)
plt.close(fig)
lines = [
    "# Certified Heston calibration under quote uncertainty",
    "",
    "**Clean research report | 24 November 2026**",
    "",
    "## Abstract",
    "",
    f"We study reusable local certificates for two-parameter Heston least-squares calibration under bounded quote perturbations. A centered third-order gradient enclosure, with certified Fourier derivatives through order four, certifies the full observed half-spread boxes in three historical Cboe snapshots where the preceding moving-box implementation failed. All {len(mu)} market quote updates meet the fixed parameter and held-out-price tolerances. A structured 36-case simulation study certifies {basepass} cases under its primary finite policy; exploratory higher-order refinement raises this to {finalpass}. The report proves conditional local inclusion, regional uniqueness, parameter and output error bounds, finite grid selection, and a corrected domain-expansion error decomposition. It does not establish five-dimensional global calibration optimality or uniform convergence of the implemented PDE scheme. These limitations are part of the result, not omitted hypotheses.",
    "",
    "## 1. Research question and contribution",
    "",
    "For a fixed nuisance vector, can a neighborhood of quotes be processed with rigorous model-relative parameter and output-price errors, without rerunning a high-resolution reference solver for each quote? The practical obstacle is overestimation in interval Hessians and predictor defects. The present implementation computes the low-order objective derivatives at the center before taking absolute values, preserving cancellations, and bounds only the higher-order remainders over a parameter housing. The foundational inclusion and contraction ideas are established prior work [3,4]; no novelty of the fixed-point theorem is claimed.",
    "",
    "Three errors must remain separate: market model misfit, movement of the calibrated parameters when observations change, and numerical error relative to the exact model-calibrated target. This work reduces the conservatism of the third error certificate. It does not claim improved market fit or trading performance.",
    "",
    "## 2. Reproducible design and data",
    "",
    "The market study uses official Cboe sample files [8]: SPXW on 25 August 2023 at 15:45, and SPX on 21 September 2023 at 10:30 and 15:30. These are three snapshots but only two dates, with repeated intraday instruments. There are 181 selected put records, split into 95 training and 86 held-out records. The sample archive hashes, filtering/preprocessing code, training masks and nuisance estimates are supplied. Carry is estimated from training call-put pairs, then fixed; uncertainty in that estimate is not certified. AM-settled SPX timing is approximated in preprocessing and is an empirical limitation.",
    "",
    "The archived preprocessing pairs calls and puts, requires positive bid and ask not below bid, restricts spot moneyness to 0.9–1.1 and expiries to 14–220 days, selects three expiries near 30, 90 and 180 days and up to 21 strikes per expiry, and splits by alternating strike rank. Training pairs estimate C-P=A-DK; F=A/D, normalized strikes are 100K/F and normalized puts are 100P/A. The resulting normalized pricing problem uses S0=100 and r=0. These fixed preprocessing values define the certified problem; they are not a proof that historical carry was known exactly.",
    "",
    "The main simulation design fixes six (v0,theta) pairs: (0.02,0.03), (0.04,0.04), (0.08,0.06), (0.025,0.08), (0.06,0.025), (0.12,0.10). It combines two maturity profiles (0.05,0.10,0.20) and (0.25,1,2), strikes 90,100,110, and absolute quote halfwidths 0.001,0.01,0.02. Nuisance parameters are kappa=2, xi=0.3, rho=-0.7, with r=0.02. This gives 36 structured cases, not a large independent population. Synthetic observations are saved binary floating-point Fourier values; the exact loss is defined using those actual input numbers.",
    "",
    "Finite work policies and exploratory changes are specified in PROTOCOL.md. The primary simulation policy tests (tiles per axis,remainder factor)=(1,0.25),(2,0.25),(2,0.5). Higher-order rescue tests were added after observing failures and are exploratory. Failed attempts remain in machine-readable results. Offline timings below include numerical integration; concurrent execution means they are descriptive, not a controlled speed benchmark.",
    "",
    "## 3. Main results",
    "",
    "| Snapshot | Full half-spread | q upper bound | Positive minimum self-map margin | Family seconds | Accepted updates | Worst held-out RMS bound |",
    "|---|---|---:|---:|---:|---:|---:|",
]
for z in online:
    f = read(R / "results" / z["family_file"])
    lines.append(
        f"| {z['surface']} | Yes | {f['q']['mid']:.6f} | {min(v['mid'] for v in f['margin']):.3g} | {f['seconds']:.2f} | {sum(v['accepted'] for v in z['updates'])}/100 | {max(v['price_bound_rms'] for v in z['updates']):.6g} |"
    )
lines += [
    "",
    "Acceptance requires the componentwise variance-parameter bound to be below 0.0002 and the held-out-price RMS bound below 0.005, in normalized S0=100 units. The family theorem covers every quote vector in the stated box; the 100 updates per snapshot test the actual online pipeline. Twenty updates use randomized sign patterns and eighty use interior uniforms; binary samples are moved inward to ensure exact box membership.",
    "",
    "![Certification results](results.png)",
    "",
    f'The primary simulation policy passes {basepass}/36 families. The exploratory higher-order policy additionally certifies {len(rescued)} previously unresolved cases, for {finalpass}/36 overall. For the {basepass} primary accepted families, {len(su)} online updates were evaluated on the calibration contracts; {sum(v.get("accepted",False) for v in su)} meet both fixed tolerances. These simulated output checks are not held-out-data tests. Refused families are not silently replaced by successful subsets.',
    "",
    "| Simulation case | Primary status | Rescue status |",
    "|---|---|---|",
]
for p, z in sims:
    if not z["certified"]:
        lines.append(
            f"| {p.stem} | Unresolved | {'Certified' if p.name in rescued else 'Unresolved'} |"
        )
lines += [
    "",
    "All unresolved primary cases occur in the shortest-maturity profile at the largest tested quote halfwidth. Failure causes include conservative derivative bounds, exhausted tail budgets for wide parameter intervals, and the parameter housing leaving the declared feasible region. These failures do not prove the absence of a solution. The algorithm returns an explicit unresolved status rather than weakening the criterion.",
    "",
    "## 4. Verification and comparator correction",
    "",
    f'Analytic tests include 9 assertions for an exactly soluble linear map, 3001 nonlinear-polynomial consistency assertions for each of the third- and fourth-order constructions, and 401 online nonlinear checks. The saved-family construction and market updates are replayed from their derivative balls: {verification["checks"]} checks in the final recorded run. This tests arithmetic serialization and execution, not independent validity of the inherited Fourier implementation.',
    "",
    f'An initial comparison against unqualified floating refits produced {audit["initial_exceedances"]} componentwise exceedances among {audit["updates"]} simulated updates. A floating optimizer output is not the exact minimizer, and its Fourier prices are not exact either. The corrected comparison encloses both sides: parameter differences must be at most the sum of both parameter bounds, and price differences at most the sum of both price bounds. There are {audit["two_sided_exceedances"]} exceedances in those two-sided checks. For one affected update in each of {len(audit["direct_spots"])} affected families, direct interval Fourier integrals were recomputed at the reference candidate, instead of reusing Taylor jets; these checks have {audit["direct_spot_exceedances"]} exceedances. Initial records are preserved. The resulting consistency is evidence supporting the implementation, not a substitute for the proofs.',
    "",
    "## 5. Automatic PDE grid selection",
    "",
    "The candidate generator uses a nonuniform log-stock/variance grid, full-matrix Crank–Nicolson time stepping, initial half-step damping and cubic interpolation. Candidate grids are ordered by the declared nx*nv*nt proxy: (64,32,48), (128,64,96), (192,96,144), with fixed L=4 and vmax=5. The output check adds the difference from the certified Taylor price to its calibrated-target error bound, using the triangle inequality. It accepts the first candidate meeting RMS tolerance 0.005. This certifies finite outputs, not every point of a continuous surface or optimality among arbitrary grids.",
    "",
    "| Snapshot | Update | Chosen nx/nv/nt | Certified RMS upper bound |",
    "|---|---:|---|---:|",
]
for z in grids:
    h = z["history"][-1]
    g = h["grid"]
    lines.append(
        f"| {z['surface']} | {z['update']} | {g['nx']}/{g['nv']}/{g['nt']} | {h['price_bound_rms_upper']:.6g} |"
    )
lines += [
    "",
    "## 6. Interpretation and unresolved objectives",
    "",
    "The full-half-spread result is a substantial enlargement over v5, which certified only 10% of the observed half-spread in these three snapshots. It is still a two-parameter regional statement with fixed nuisance and carry estimates. The objective and observed quotes have not been improved. Earlier held-out fitting diagnostics remain model-fit diagnostics; this release does not turn a poor market fit into a good one.",
    "",
    "The original fixed-domain uniform-convergence assertion is false for inexact boundary values. Appendix D supplies an explicit exit bound and a conditional domain-expansion/residual theorem. The PDE code does not yet construct and verify the required continuous residual reconstruction, so that theorem is not asserted for the implementation. Five-dimensional global calibration optimality, unknown-carry uncertainty, universal successful certification, independent-market-date validation, formal code verification and a top-journal novelty claim remain unestablished. A clean release is a coherent, reproducible statement of what is supported; it is not a declaration that these larger objectives have been solved.",
    "",
    "## 7. Proofs",
    "",
    (R / "paper/THEORY.md").read_text(),
    "",
    (R / "paper/INHERITED_ORACLE_PROOF.md").read_text(),
    "",
    (R / "paper/DOMAIN_CONVERGENCE.md").read_text(),
    "",
    (R / "paper/IMPLEMENTATION_MAP.md").read_text(),
    "",
    (R / "paper/REFERENCES.md").read_text(),
]
timing = [
    "### Offline and online cost",
    "",
    "| Snapshot | Total attempted offline seconds | Median update seconds | Median refit seconds | Estimated break-even updates |",
    "|---|---:|---:|---:|---:|",
]
import math

for z in online:
    offline = (
        sum(f["seconds"] for p, f in market if f.get("surface") == z["surface"])
        + z["offline_seconds"]
    )
    reuse = statistics.median(v["reuse_seconds"] for v in z["updates"])
    refit = statistics.median(v["refit_seconds"] for v in z["updates"])
    breakeven = math.ceil(offline / (refit - reuse)) if refit > reuse else None
    timing.append(
        f"| {z['surface']} | {offline:.2f} | {reuse:.5f} | {refit:.5f} | {breakeven} |"
    )
timing += [
    "",
    "Offline totals include refused market attempts and held-out derivative preparation. At 100 updates per snapshot this study does not demonstrate amortized total-time savings. The break-even figures are arithmetic projections from these measured medians, not observed long-run benchmarks; resource contention and data changes can invalidate the projection. The floating refit baseline is not itself a certified algorithm.",
    "",
]
report = "\n".join(lines).replace(
    "## 4. Verification and comparator correction",
    "\n".join(timing) + "\n## 4. Verification and comparator correction",
)
(R / "paper/FYP_Clean_Report.md").write_text(report)
zh = f"""# FYP clean 版交付说明\n\n整理日期：2026-11-24。\n\n本版整理了可运行代码、固定输入、全部实验记录、条件定理证明和学习 notebook。它没有解决全部原始目标，也没有把未证明的结论改名为已完成。\n\n## 已完成且有证据的改进\n\n- 三个真实快照均通过完整观测半价差的二维局部认证；v5 只通过到 10%。\n- 300 次真实报价更新全部达到参数 0.0002、留出价格 RMS 0.005 的预设误差阈值。单位是 S0=100 归一化价格；参数是方差参数。\n- 36 个模拟案例，主策略通过 {basepass} 个；探索性高阶修正后通过 {finalpass} 个，仍有 {36-finalpass} 个未认证。\n- 主策略通过的模拟案例共做 {len(su)} 次在线更新，{sum(v.get('accepted',False) for v in su)} 次达到阈值。模拟价格输出使用校准合约，不能称留出验证。\n- 6 次实际 PDE 输出的自动网格选择均通过价格误差检查；选择的是有限候选列表中的首个合格网格。\n- 修复了比较方法：原来把浮点重拟合当精确真值，产生 {audit['initial_exceedances']} 个分量超界；给双方误差都加上证书后，超界为 {audit['two_sided_exceedances']}；直接积分抽查 {len(audit['direct_spots'])} 个受影响案例，超界为 {audit['direct_spot_exceedances']}。原始记录仍保留。\n\n## 仍不能声称解决的内容\n\n五维全局最优；现有 PDE 程序在整个原始域上的统一收敛；carry 与其他固定参数的不确定性；所有输入必然认证成功；多市场、多日期外部验证；顶刊原创性与录用质量。固定错误边界上的旧收敛命题给出了反例，并补充了域扩张与连续残差控制下的条件定理，但尚未验证具体 PDE 程序满足后者的全部条件。\n\n## 从哪里开始\n\n先看本说明，再看 FYP_Clean_Report.pdf 的实验与限制，最后按 FYP_Clean_Learning.ipynb 学习公式和运行验证。全部运行步骤在 README.md。Notebook 在本地执行的结果单独记录；不能把它说成已经在 Colab 云端跑过。\n\n## 成本解读\n\n当前每个市场快照的 100 次更新不足以摊销离线认证开销，不能宣称总耗时已经比逐次重拟合更快。报告列出了全部失败尝试与输出准备的成本，以及明确标为预测的摊销次数。\n\n## 数据边界\n\n使用 Cboe 官方历史样本，共两天、三个快照、181 条筛选后的 put 记录，其中训练 95 条、留出 86 条。没有新增独立日期。本版提高认证能力，不代表改善市场拟合精度。完整证明、公式与文献见英文报告及 paper/ 中的源文件。\n"""
(R / "FYP_Clean_Status_ZH.md").write_text(zh)
print("built report", basepass, finalpass, len(mu), len(su))
