from pathlib import Path
import json

R = Path(__file__).resolve().parent
cells = []


def md(s):
    cells.append(dict(cell_type="markdown", metadata={}, source=s.splitlines(True)))


def code(s):
    cells.append(
        dict(
            cell_type="code",
            metadata={},
            source=s.splitlines(True),
            execution_count=None,
            outputs=[],
        )
    )


md(
    """# Heston FYP：clean 版学习与复现
先明确结论：完整半价差的三个市场快照已通过二维局部认证；五维全局最优和具体 PDE 程序的统一收敛并未完成。不能把“条件定理成立”理解为“所有输入都能通过”。

建议顺序：结果 → 一个更新的证书 → 数学证明 → 验证 → 完整重跑。"""
)
code(
    """import sys, json, subprocess
from pathlib import Path
ROOT=Path.cwd()
if (ROOT/'fyp_clean').exists(): ROOT=ROOT/'fyp_clean'
if not (ROOT/'src/higher_order.py').exists():
    from google.colab import files
    import zipfile, io
    uploaded=files.upload()
    archive=next(v for k,v in uploaded.items() if k.endswith('.zip'))
    with zipfile.ZipFile(io.BytesIO(archive)) as z:
        for info in z.infolist():
            if not (Path.cwd()/info.filename).resolve().is_relative_to(Path.cwd().resolve()):
                raise ValueError('Unsafe archive path')
        z.extractall(Path.cwd())
    ROOT=Path.cwd()/'fyp_clean'
assert (ROOT/'src/higher_order.py').exists()
if 'google.colab' in sys.modules:
    subprocess.run([sys.executable,'-m','pip','install','-r',str(ROOT/'requirements.txt')],check=True)
sys.path.insert(0,str(ROOT/'src'))
print(ROOT)
"""
)
md(
    """## 1. 区分三种误差
1. 模型拟合市场的误差：本版没有声称改善。
2. 报价改变后，真正校准参数的变化：不是数值误差。
3. 程序输出与精确模型校准目标之间的误差：这是本版认证的对象。

下面显示全部已保存家族判定，包含失败。"""
)
code(
    """import pandas as pd
records=[]
for p in sorted((ROOT/'results').glob('*.json')):
    if p.name.startswith(('market_','sim_','order4_','refinement_')):
        z=json.loads(p.read_text())
        records.append(dict(case=p.stem,certified=z['certified'],q=z.get('q',{}).get('mid'),error=z.get('error')))
display(pd.DataFrame(records))
"""
)
md(
    """## 2. 亲自计算一个完整半价差内的报价更新
固定 nuisance 与 carry 后，家族证书覆盖整个报价盒。当前例子用中心报价，也可以在盒内改变 quote；盒外输入会被拒绝。parameter_error 是各方差参数的误差界；price_errors 是相对精确校准目标的各输出价格误差界。"""
)
code(
    """from flint import ctx
from online import certify_update
ctx.dps=40
market=json.loads(sorted((ROOT/'results').glob('online_*.json'))[0].read_text())
family=json.loads((ROOT/'results'/market['family_file']).read_text())
quote=[v['mid'] for v in family['y']]
result=certify_update(family,quote,market['output_jets'])
assert result['certified']
print('candidate:',result['a'])
print('parameter bounds:',[v['mid'] for v in result['parameter_error']])
print('largest pointwise price bound:',max(v['mid'] for v in result['price_errors']))
"""
)
md(
    """## 3. 数学依据
核心条件是 $\\eta+Ee<e$，而不只是 $q<1$。移动预测 $p(y)=c+M(y-y_0)$ 周围的盒必须映射到自身。报告给出了中心化高阶误差界、完整固定点证明和价格误差传播。"""
)
code(
    """from IPython.display import Markdown, display, Image
display(Markdown((ROOT/'paper/THEORY.md').read_text()))
display(Image(filename=str(ROOT/'paper/results.png')))
"""
)
md(
    """## 4. 运行验证
解析模型检查算法公式；保存的区间数重放检查计算与序列化。两者都不能替代对 Fourier oracle 和数学证明的独立审阅。浮点重拟合也必须有自己的误差预算。"""
)
code(
    """for script in ['test_analytic.py','test_nonlinear.py','test_order4.py','test_online.py','test_data_reproduction.py','verify.py']:
    subprocess.run([sys.executable,str(ROOT/script)],cwd=ROOT,check=True)
audit=json.loads((ROOT/'results/comparator_audit.json').read_text())
print({k:audit[k] for k in ['initial_exceedances','two_sided_exceedances','direct_spot_exceedances','updates']})
"""
)
md(
    """## 5. 查看自动网格选择
这里证明的是所评估合约上的有限输出误差。它没有证明连续价格面处处收敛，也没有搜索所有可能网格。"""
)
code(
    """grids=json.loads((ROOT/'results/grids.json').read_text())
display(pd.DataFrame([dict(surface=z['surface'],update=z['update'],accepted=z['accepted'],grid=z['history'][-1]['grid'],RMS_bound=z['history'][-1]['price_bound_rms_upper']) for z in grids]))
"""
)
md(
    """## 6. 从头重跑（可选，耗时较长）
默认使用已保存结果。若启用，会先备份 results 再重算，不修改原始数据。更高阶救援是观察主实验失败后追加的探索性分析。重新运行的计时和末位区间舍入不必相同，但每次都要重新检查严格不等式。"""
)
code(
    """RECOMPUTE=False
if RECOMPUTE:
    import shutil,datetime
    stamp=datetime.datetime.now().strftime('%Y%m%d_%H%M%S')
    shutil.move(str(ROOT/'results'),str(ROOT/('results_backup_'+stamp)))
    (ROOT/'results').mkdir()
    tasks=[['run_market.py'],['run_simulation.py','0'],['run_simulation.py','1'],['run_order4.py'],['run_final_refinement.py'],['run_online.py'],['run_sim_online.py'],['audit_comparators.py'],['run_grids.py'],['verify.py'],['build_report.py']]
    for task in tasks:
        subprocess.run([sys.executable,str(ROOT/task[0]),*task[1:]],cwd=ROOT,check=True)
"""
)
md(
    """## 7. 仍然未解决什么
未通过的模拟家族会返回 UNRESOLVED。五维全局最优、carry 不确定性、具体 PDE 离散格式的统一收敛、多日期外部验证及顶刊原创性均没有建立。域扩张定理见 paper/DOMAIN_CONVERGENCE.md，其连续残差假设尚未在 PDE 实现中完成验证。"""
)
for i, c in enumerate(cells):
    c["id"] = f"clean-{i:03d}"
nb = dict(
    cells=cells,
    metadata=dict(
        kernelspec=dict(display_name="Python 3", language="python", name="python3"),
        language_info=dict(name="python", version="3.12"),
    ),
    nbformat=4,
    nbformat_minor=5,
)
(R / "FYP_Clean_Learning.ipynb").write_text(
    json.dumps(nb, ensure_ascii=False, indent=2)
)
