"""Build a portable research archive with a SHA-256 content manifest."""

from pathlib import Path
import hashlib
import json
import zipfile

ROOT = Path(__file__).resolve().parent
OMIT_DIRS = {"__pycache__", "cache", "pdf_review", "pdf_review_final", "node_modules"}
OMIT_FILES = {"MANIFEST.json", "math_input.json", "math_output.json"}


def included(path):
    relative = path.relative_to(ROOT)
    return (
        path.is_file()
        and not any(part in OMIT_DIRS for part in relative.parts)
        and path.name not in OMIT_FILES
        and not path.name.endswith((".pyc", ".tmp"))
        and not any(part.startswith("results_backup_") for part in relative.parts)
    )


files = sorted(p for p in ROOT.rglob("*") if included(p))
manifest = {
    "format": 1,
    "scope": "SHA-256 of every archive member except this manifest itself",
    "files": {
        str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
        for p in files
    },
}
mp = ROOT / "MANIFEST.json"
mp.write_text(json.dumps(manifest, indent=2) + "\n")
archive = ROOT.parent / "FYP_Clean_Release.zip"
with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as z:
    for p in files + [mp]:
        z.write(p, arcname=str(Path(ROOT.name) / p.relative_to(ROOT)))
print(json.dumps({"archive": str(archive), "members": len(files) + 1, "bytes": archive.stat().st_size}))
