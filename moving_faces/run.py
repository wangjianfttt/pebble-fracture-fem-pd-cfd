"""Build an isolated copy of one recorded case. No time integration with --build-only."""
from pathlib import Path
import json, os, shutil, subprocess, sys, argparse, tempfile
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
CASES=json.loads((HERE/'cases.json').read_text())
STATIC=['round1311','round10488','flat1311','flat10488']+[k+str(m) for k in ['refine','patch'] for m in [1,2,4]]
def call(args,d,env):
    subprocess.run(args,cwd=d,env=env,check=True)
def run(name,output=None,steps=None,check=False):
    static=name in STATIC
    if static:
        mesh=1311 if name.endswith('1311') else 10488
        cfg=CASES[f'disk24_{mesh}_cell_MD']
    else:
        cfg=CASES[name]
    if not check and output is None: raise ValueError('Please specify a new output directory.')
    if output is not None:
        output=Path(output).resolve()
        if output.exists(): raise FileExistsError(output)
        output.parent.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ)
    for k in ['PYTHONOPTIMIZE','PYTHONPATH','PENALTY','FIX','MID_TOL','RUS','NOWORK','FRACTION','FEM_MESH75','SAVE_STATES']:env.pop(k,None)
    for k in ['OPENBLAS','OMP','VECLIB_MAXIMUM','MKL','NUMEXPR']:env[k+'_NUM_THREADS']='1'
    env.update(cfg['environment'])
    with tempfile.TemporaryDirectory() as tmp:
        d=Path(tmp)
        for filename,rel in cfg['files'].items():
            shutil.copyfile(ROOT/rel,d/filename)
        compiler=env.get('CXX','clang++' if sys.platform=='darwin' else 'g++')
        if static:
            for fn in ('elastic.py','refined.py','driver.py','bond131.cpp'):
                shutil.copyfile(HERE/'src'/fn,d/fn)
            inputs={'static':'bond131'}
        else:
            inputs={n:n for n in ['midbond','cell',cfg['gas']]}
        for so,cpp in inputs.items():
            cmd=[compiler,'-std=c++17','-O3','-fPIC','-shared']
            if not static: cmd+=['-DNP22=4224']
            call(cmd+[cpp+'.cpp','-o',so+'.so'],d,env)
        if check:
            init='import ctypes; ctypes.CDLL("./static.so").internal' if static else 'import mid; '+('import closure' if name.startswith('disk') else 'import midcontact')
            call([sys.executable,'-B','-c',init],d,env)
            print('Build OK',name,flush=True)
            return
        if static:
            if name.startswith(('round','flat')):
                args=['elastic.py',str(mesh),name[:-len(str(mesh))]]
            else:
                m=name[-1]
                if name.startswith('patch'):
                    shutil.copyfile(HERE/'contact'/f'n10488_m{m}.csv',d/f'input_n10488_m{m}.csv')
                args=['driver.py' if name.startswith('patch') else 'refined.py',str(mesh),m]
            call([sys.executable,'-B',*args],d,env)
            output.mkdir()
            for p in d.glob('*.csv'):
                if not p.name.startswith('input_'):shutil.copyfile(p,output/p.name)
            for p in d.glob('*_state.npz'):shutil.copyfile(p,output/p.name)
        else:
            if steps is None or not 1<=steps<=47999: raise ValueError('Use --steps 1..47999 or --full.')
            call([sys.executable,'-B','mid.py',cfg['gas'],str(steps),str(output)],d,env)
            import numpy as np
            with np.load(output/'final.npz') as f:assert f['k']==steps+1
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case',choices=list(CASES)+STATIC)
    parser.add_argument('output',nargs='?')
    flag=parser.add_mutually_exclusive_group(required=True)
    flag.add_argument('--steps',type=int)
    flag.add_argument('--full',action='store_true')
    flag.add_argument('--build-only',action='store_true')
    a=parser.parse_args()
    if a.case in STATIC and a.steps is not None:parser.error('For static cases use --full or --build-only.')
    run(a.case,a.output,47999 if a.full else a.steps,a.build_only)
