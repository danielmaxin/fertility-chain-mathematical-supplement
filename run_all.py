"""Run the complete finite reproducibility suite. Do not use python -O."""
from pathlib import Path
import subprocess
import json
import sys
root=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run without -O; assertions are essential.")
for name in ("verify_witness.py","verify_ordered_filter.py","verify_exact_certificates.py","reproduce_pest_example.py","reproduce_three_grade.py"):
    subprocess.run([sys.executable,str(root/name)],cwd=root,check=True)
subprocess.run([sys.executable,"-m","unittest","discover","-s","discovery","-p","test_*.py"],cwd=root,check=True)
for archived in sorted((root/"certificates").glob("*_certificate.json")):
    with archived.open() as f, (root/archived.name).open() as g:
        assert json.load(f)==json.load(g), f"Certificate mismatch: {archived.name}"
print("All exact checks, archived certificate comparisons and numerical reproductions completed.")
