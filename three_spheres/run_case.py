"""Stage the source and input files for one mesh and time integration scheme."""
from pathlib import Path
import argparse, json, os, shutil, subprocess, sys, tempfile
import numpy as np
ROOT=Path(__file__).resolve().parent
cases=json.loads((ROOT/'cases.json').read_text())
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
for key in ['PYTHONPATH','FRACTION','RUS','PENALTY','NOWORK','PYTHONOPTIMIZE']:env.pop(key,None)
def run(case,law,out,steps):
 cfg=cases[case]
 if out.exists():raise FileExistsError(out)
 if not 1<=steps<=cfg['steps']:raise ValueError(steps)
 with tempfile.TemporaryDirectory() as tmp:
  d=Path(tmp)
  for name,path in cfg['files'].items():shutil.copyfile(ROOT/path,d/name)
  for stem in (law,'cell','damage134' if cfg['driver']=='restart.py' else 'midbond'):
   if (d/(stem+'.so')).exists():continue
   subprocess.run([os.getenv('CXX','clang++' if sys.platform=='darwin' else 'g++'),'-std=c++17','-O3','-fPIC','-shared','-DNP22='+str(cfg['points']),stem+'.cpp','-o',stem+'.so'],cwd=d,check=True)
  subprocess.run([sys.executable,'-B',cfg['driver'],law,str(steps),str(out.resolve())],cwd=d,env=env,check=True)
 with np.load(out/'final.npz') as z:assert int(z['k'])==1+steps
 print(case,law,steps,'OK',flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser()
 p.add_argument('case',choices=cases)
 p.add_argument('law',choices=['cell','wave'])
 p.add_argument('output',type=Path)
 g=p.add_mutually_exclusive_group(required=True)
 g.add_argument('--steps',type=int)
 g.add_argument('--full',action='store_true')
 a=p.parse_args()
 run(a.case,a.law,a.output,cases[a.case]['steps'] if a.full else a.steps)
