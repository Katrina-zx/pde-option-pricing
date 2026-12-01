import os, json
from pathlib import Path
from IPython.display import display

R = Path(__file__).resolve().parent
os.chdir(R)
nb = json.loads((R / "FYP_Clean_Learning.ipynb").read_text())
ns = {"display": display}
count = 0
for cell in nb["cells"]:
    if cell["cell_type"] == "code":
        exec(compile("".join(cell["source"]), f"cell-{count}", "exec"), ns)
        count += 1
(R / "logs/notebook_validation.json").write_text(
    json.dumps(
        dict(
            executed_cells=count,
            environment="local Python, not Google Colab",
            recompute=False,
        ),
        indent=2,
    )
)
print("EXECUTED", count, "CODE CELLS")
