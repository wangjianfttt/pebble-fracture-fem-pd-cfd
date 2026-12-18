"""Build and run one of the eight published three-pebble configurations."""
import argparse,shutil,subprocess,tempfile,json,os,sys,hashlib
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
CASES=json.loads((ROOT/'cases.json').read_text())
env=dict(os.environ,OPENBLAS_NUM_THREADS='1',VECLIB_MAXIMUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1')
for key in ['PYTHONPATH','FRACTION','RUS','PENALTY','NOWORK','PYTHONOPTIMIZE']:env.pop(key,None)
def call(where,args):
 subprocess.run([sys.executable,*map(str,args)],cwd=where,env=env,check=True)
def stage(case,d,libs):
 for name,rel in CASES[case]['source'].items():shutil.copyfile(ROOT/rel,d/name)
 n=CASES[case]['points']
 if n not in libs:
  call(d,['build.py'])
  libs[n]={p.name:p.read_bytes() for p in d.glob('*.so')}
  assert len(libs[n])==3
 else:
  for name,blob in libs[n].items():(d/name).write_bytes(blob)
def compare(case,law,folder,expected):
 for nm in ['history','energy']:
  frame=pd.read_csv(folder/f'{nm}_{law}.csv',float_precision='round_trip')
  ref=pd.read_csv(ROOT/'reference'/f'{case}_{law}_{nm}_{expected}.csv',float_precision='round_trip')
  pd.testing.assert_frame_equal(frame,ref,check_exact=True)
def run(case,law,d,steps,folder,restart=None):
 args=['run.py',law,steps,folder.resolve()]
 if restart:args.append(restart.resolve())
 call(d,args)
def check(saved=None):
 libs={}
 for case,cfg in CASES.items():
  with tempfile.TemporaryDirectory() as name:
   d=Path(name);stage(case,d,libs)
   for law in ('cell','wave'):
    a=d/(law+'_start')
    run(case,law,d,3,a)
    compare(case,law,a,'start')
    b=d/(law+'_resume')
    run(case,law,d,2,b,a/'final.npz')
    compare(case,law,b,'resume')
    if saved:
     c=d/(law+'_late')
     run(case,law,d,3,c,Path(saved)/f'{case}_{law}.npz')
     compare(case,law,c,'late')
    print('matched',case,law,'early+resume'+('+late' if saved else ''),flush=True)
if __name__=='__main__':
 if not __debug__:raise RuntimeError('Use normal Python with assertions enabled.')
 for ln in (ROOT/'SHA256.txt').read_text().splitlines():
  h,f=ln.split('  ');assert hashlib.sha256((ROOT/f).read_bytes()).hexdigest()==h,f
 p=argparse.ArgumentParser()
 p.add_argument('--check',action='store_true')
 p.add_argument('--case',choices=CASES)
 p.add_argument('--law',choices=['cell','wave'])
 p.add_argument('--output',type=Path)
 p.add_argument('--restart',type=Path)
 p.add_argument('--steps',type=int)
 a=p.parse_args()
 if a.check:
  if any([a.case,a.law,a.output,a.restart,a.steps is not None]):p.error('Use --check alone')
  check()
 else:
  if not (a.case and a.law and a.output):p.error('Specify --case, --law, --output')
  if a.output.exists():p.error('Output must be a new directory')
  first=1 if not a.restart else int(np.load(a.restart)['k'])
  steps=CASES[a.case]['end']-first if a.steps is None else a.steps
  if not 0<steps<=CASES[a.case]['end']-first:p.error('Invalid step count')
  with tempfile.TemporaryDirectory() as name:
   d=Path(name);stage(a.case,d,{})
   run(a.case,a.law,d,steps,a.output,a.restart)
  with np.load(a.output/'final.npz') as z:assert int(z['k'])==first+steps
  (a.output/'case.json').write_text(json.dumps(dict(case=a.case,law=a.law,initial=first,final=first+steps),indent=2))
