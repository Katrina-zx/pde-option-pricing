"""Render Markdown + MathJax SVG into an offline HTML and a PDF."""

from pathlib import Path
import re, json, subprocess, os, sys
import markdown
from weasyprint import HTML

R = Path(__file__).resolve().parent
s = (R / "FYP_Clean_Report.md").read_text()
formula = []


def stash(m):
    display = m.group(0).startswith("$$")
    tex = m.group(0)[2:-2] if display else m.group(0)[1:-1]
    token = f"MATHPLACEHOLDER{len(formula):05d}"
    formula.append({"tex": tex.strip(), "display": display})
    return ("\n\n" + token + "\n\n") if display else token


s = re.sub(r"\$\$[\s\S]*?\$\$|\$[^\n$]+\$", stash, s)
(R / "math_input.json").write_text(json.dumps(formula))
node = os.environ.get("CODEX_PRIMARY_RUNTIME_NODE", "node")
subprocess.run(
    [
        node,
        str(R / "render_math.cjs"),
        str(R / "math_input.json"),
        str(R / "math_output.json"),
    ],
    check=True,
)
body = markdown.markdown(s, extensions=["tables", "fenced_code", "sane_lists"])
math = json.loads((R / "math_output.json").read_text())
for i, svg in enumerate(math):
    token = f"MATHPLACEHOLDER{i:05d}"
    if formula[i]["display"]:
        body = body.replace(
            "<p>" + token + "</p>", '<div class="equation">' + svg + "</div>"
        )
    else:
        body = body.replace(token, '<span class="inline-math">' + svg + "</span>")
css = """@page{size:A4;margin:21mm 20mm 20mm;@bottom-left{content:"Heston calibration | Clean research report";font-size:8pt;color:#637184}@bottom-right{content:counter(page);font-size:9pt;color:#637184}}body{font-family:"DejaVu Serif",serif;font-size:10pt;line-height:1.48;color:#182435}h1{font-family:"DejaVu Sans",sans-serif;font-size:24pt;line-height:1.17;color:#143e55;margin:0 0 18pt}h2{font-family:"DejaVu Sans",sans-serif;font-size:14pt;line-height:1.25;color:#143e55;margin:22pt 0 10pt;break-after:avoid}h3{font-size:11pt;margin:15pt 0 8pt;break-after:avoid}p{margin:7pt 0;orphans:3;widows:3}table{break-inside:avoid;border-collapse:collapse;width:100%;font-family:"DejaVu Sans",sans-serif;font-size:7.4pt;line-height:1.35;margin:12pt 0;table-layout:auto}th{background:#e7eff4;border-bottom:1pt solid #557184}td,th{padding:5pt 4pt;text-align:left;border-bottom:.4pt solid #d7dfe5;overflow-wrap:anywhere}thead{display:table-header-group}tr{break-inside:avoid}a{color:#285b76;text-decoration:none;overflow-wrap:anywhere}code{font-family:"DejaVu Sans Mono",monospace;font-size:8pt;overflow-wrap:anywhere}pre{white-space:pre-wrap;background:#f1f4f6;padding:10pt;font-size:8pt}img{max-width:100%;height:auto}.equation{text-align:center;margin:12pt 0;break-inside:avoid}.equation mjx-container{max-width:100%}.equation svg{max-width:100%;height:auto}.inline-math svg{vertical-align:middle}strong{font-weight:bold}"""
html = (
    '<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>Certified Heston Calibration</title><style>'
    + css
    + "</style></head><body>"
    + body
    + "</body></html>"
)
(R / "FYP_Clean_Report.html").write_text(html)
HTML(string=html, base_url=str(R)).write_pdf(R / "FYP_Clean_Report.pdf")
print("Rendered", len(formula), "mathematical expressions")
