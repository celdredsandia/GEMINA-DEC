"""Inputs for the dissipative gemina-run cases of the report. Usage: dissipative_runs.py CONFIG_DIR OUTPUT_DIR, where CONFIG_DIR is configs/maxwell."""
import sys,yaml,copy,itertools
C, OUT = sys.argv[1].rstrip("/") + "/", sys.argv[2].rstrip("/")
def ts(m,**k):
    t={'method':m,**k}
    if m.startswith('ec'): t={'method':'energy-conserving','energy-conserving':{'stages':int(m[2]),'quadrature_points':6,'rtol':1e-13},**k}
    return t
jobs=[]
def put(name,c):
    c['output']={'directory':f"{OUT}/out-{name}",'stats_every':c['output'].get('stats_every',1)}
    yaml.safe_dump(c,open(f"{OUT}/{name}.yaml", "w"),sort_keys=False); jobs.append(name)
M=['ec1','ec2','implicit-midpoint','sdirk2','sdirk3']
base=yaml.safe_load(open(C+'charge-relaxation.yaml'))
for m,x in itertools.product(M,[.1,.5,1,2,5,10,50]):
    c=copy.deepcopy(base); s=100.
    c['model']['metric_brackets'][0]['conductivity']=s; c['initial-conditions']['params']['conductivity']=s
    c['mesh']['cells']=[6,6,6]
    c['timestepping']=ts(m,dt=x/s,num_steps=6); c['output']={'stats_every':1}; put(f'stiff_{m}_{x}',c)
base=yaml.safe_load(open(C+'damped-cavity.yaml'))
for m,dt in itertools.product(M+['rk4'],[.04,.02,.01]):
    c=copy.deepcopy(base); c['mesh']['cells']=[8,8,8]
    c['timestepping']=ts(m,dt=dt,final_time=1.0); c['output']={'stats_every':1}; put(f'order_{m}_{dt}',c)
c=copy.deepcopy(base); c['mesh']['cells']=[8,8,8]
c['model']['metric_brackets'][0].update(conductivity=1.0,heat_conduction=0.2)
c['initial-conditions']['params'].update(conductivity=1.0); c['initial-conditions']['params']['amplitude']=2.0
c['timestepping']=ts('ec1',dt=.05,final_time=10.); c['output']={'stats_every':1}
put('equil_box',c)
c=copy.deepcopy(c); c['mesh']['geometry']={'type':'annulus','radii':[1,2],'angles':[0,90]}
c['initial-conditions']={'name':'electrostatic','params':{'wavenumbers':[1,1,1],'amplitude':10.0}}
put('equil_annulus',c)
open(f"{OUT}/jobs", "w").write('\n'.join(jobs)+'\n')
