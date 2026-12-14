"""Run the complete finite reproducibility suite. Do not use python -O."""
from pathlib import Path
import subprocess
import sys
root=Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run without -O; assertions are essential.")
for name in ("verify_witness.py","verify_ordered_filter.py","verify_exact_certificates.py","reproduce_pest_example.py","reproduce_three_grade.py"):
    subprocess.run([sys.executable,str(root/name)],cwd=root,check=True)
subprocess.run([sys.executable,"-m","unittest","discover","-s","discovery","-p","test_*.py"],cwd=root,check=True)
print("All exact checks and numerical reproductions completed.")
