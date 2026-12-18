"""Check the five transfer methods against the archived wave solution."""
from pathlib import Path
import os, subprocess, sys, tempfile, argparse
for k in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS']:os.environ[k]='1'
import numpy as np, pandas as pd
import midpoint,reference
root=Path(__file__).resolve().parent
def main():
 parser=argparse.ArgumentParser()
 parser.add_argument('--all',action='store_true',help='Use the eleven spatial and temporal resolutions.')
 args=parser.parse_args()
 saved=pd.read_csv(root.parent/'data/T2_rod_errors.csv')
 if not args.all:saved=saved.query('N==3200 and elements==640')
 ref,events=reference.exact(0,1.e-12)
 assert len(events)==18
 np.testing.assert_allclose(ref,np.load(root/'ref0.npy'),rtol=1e-8,atol=1e-9)
 with tempfile.TemporaryDirectory() as tmp:
  os.chdir(tmp)
  Path('runs').mkdir()
  subprocess.run([os.getenv('CXX','clang++' if sys.platform=='darwin' else 'g++'),'-std=c++17','-O3','-shared','-fPIC',str(root/'transfer.cpp'),'-o','transfer.so'],check=True)
  import solve
  for r in saved.itertuples(index=False):
   n,l,method=r.N,r.elements,r.method
   if method.startswith('mid'):
    a,it=midpoint.run(n,l,0,method)
   else:
    solve.run(n,l,0,method)
    a=np.load(f'runs/0_{method}_{n}_{l}.npy')
    it=1
   row=midpoint.assess(a,n,l,0,method,it)
   for k in ['V','C','J','R','work_error','energy_drift']:
    np.testing.assert_allclose(row[k],getattr(r,k),rtol=1e-5,atol=2e-9,err_msg=str((method,n,l,k)))
   print(n,l,method,'impulse error (%)',100*row['J'],flush=True)
  os.chdir(root)
if __name__=='__main__':main()
