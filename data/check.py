"""Run with Python 3 in the data directory."""
import csv,hashlib
from pathlib import Path
from math import isclose
def rows(name):
 with open(name+'.csv') as f:return list(csv.DictReader(f))
def val(a,k):return float(a[k])
def last(name,key):
 with open(name+'.csv') as f:
  k=f.readline().strip().split(',').index(key)
  for line in f:pass
 return float(line.split(',')[k])
if Path('SHA256.txt').exists():
 for line in Path('SHA256.txt').read_text().splitlines():
  h,name=line.split('  ')
  assert hashlib.sha256(Path(name).read_bytes()).hexdigest()==h,name
a=rows('T1_face_work')
assert len(a)==72 and sum(int(r['changed_patches']) for r in a)==1559
assert sum(int(r['patches']) for r in a)==3551916
print('T1',max(val(r,'weighted') for r in a))
a={r['method']:r for r in rows('T2_rod_errors') if r['N']=='3200' and r['elements']=='640'}
assert len(a)==5
j=[100*val(a[m],'J') for m in ('mid_start','mid_duration')]
print('T2 impulse error (%)',j)
assert round(j[0],2)==3.06 and round(j[1],4)==.0048
a=rows('T3_plate_force')
peaks=[round(max(val(r,'mean_N') for r in a if r['plate']==p and r['layout']==k),2) for p in ('WC','BK7') for k in ('cart','shell')]
assert peaks==[11.29,7.59,13.11,9.22]
print('T3 peaks (N)',peaks)
a,b=rows('T4_original'),rows('T5_refined')
assert (len(a),len(b))==(10,6)
for r in a:
 name=r['law']+'_'+r['code']+'_'+r['dt_ps']
 assert isclose(last('F9_'+name,'largest_fraction'),val(r,'largest_end'))
 assert isclose(last('F9_energy_'+name,'cumulative_abs_difference_nJ'),val(r,'S_nJ'))
for law,goal in [('cell',29.5),('wave',28.8)]:
 x,y=[next(val(r,'unloading_uNs') for r in t if r['law']==law and r['code']=='MD' and r['dt_ps']=='62.5') for t in [a,b]]
 print('T4 and T5',law,100*(y/x-1))
 assert round(100*(y/x-1),1)==goal
assert len(rows('F8_mesh'))==12
