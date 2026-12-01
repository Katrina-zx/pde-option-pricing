from pathlib import Path
import subprocess,sys
r=Path(__file__).resolve().parent
for name in ['test_analytic.py','test_nonlinear.py','test_order4.py','test_online.py','test_data_reproduction.py','verify.py']:
 subprocess.run([sys.executable,str(r/'fyp_clean'/name)],check=True,cwd=r)
