from pathlib import Path
import subprocess,sys,os
for file in ['damage134','wave','cell']:
 subprocess.run([os.getenv('CXX','clang++' if sys.platform=='darwin' else 'g++'),'-std=c++17','-O3','-fPIC','-shared','-DNP22=7208',file+'.cpp','-o',file+'.so'],check=True)
