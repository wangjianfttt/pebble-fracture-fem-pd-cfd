from pathlib import Path
from importlib.util import module_from_spec, spec_from_file_location
import numpy as np
def reference():
    here=Path(__file__).resolve().parent
    spec=spec_from_file_location('surface_replay',here/'wave/replay.py')
    mod=module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod.replay(np.load(here.parent/'rod/ref0.npy'),np.loadtxt(here/'wave/switch0.txt'))
