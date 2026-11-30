import json
from pathlib import Path
import subprocess
import sys
import tempfile
from math import isclose

repo=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(repo))
from history_update.update import save_evidence,link_evidence

def check(folder, mode):
    assets=Path(__file__).parent
    g=json.loads((assets/'graph.json').read_text())
    t=json.loads((assets/'batch05_task.json').read_text())
    scope=dict(context_id='synthetic',site='demo_promoter',window='0-10 min',
               mark_condition='synthetic_fixed_mark',resource_condition='synthetic_fixed_resources')
    t.update(source_directory='synthetic',expect_endpoint_panels=False,scope=scope,contrasts=[])
    hist=folder/'history';hist.mkdir(parents=True)
    values=[(.4,.35,1.33),(.25,.50,1.27),(.4,.5,1.48)]
    if mode=='collinear': values[1]=(.60,.40,1.66)
    if mode=='near': values[1]=(.60,.400000001,1.66)
    for n,(x,y,j) in enumerate(values,1):
        p='synthetic_panel'; cond='t'+str(n)
        t['contrasts'].append(dict(panel=p,control='ref',treated=cond,role='holdout' if n==3 else 'fit'))
        for arm,readings in [('ref',(.2,.3,1.)),(cond,(x,y,j))]:
            if arm=='ref' and n>1: continue
            for i,value in enumerate(readings):
                f=dict(scope,object_id='EGR1',condition_id=arm,panel=p)
                if i<2:
                    e=g['edges'][i]
                    f.update(quantity='window_mean_site_occupancy',tf_id=e['source'],state_id=e['source_state'],unit='occupancy_fraction')
                else: f.update(quantity='initiation_rate_per_copy',unit='initiations/(copy*min)')
                eid,_=save_evidence(dict(kind='observation',fields=f,value=value,raw_value=str(value),
                         source_file='synthetic/'+arm+'.tsv',source_line=2+i),history_dir=hist)
                link_evidence(eid,object_kind='gene',object_id='EGR1',history_dir=hist)
    task=folder/'task.json';task.write_text(json.dumps(t))
    r=json.loads(subprocess.check_output([sys.executable,str(repo/'run.py'),'fit-multi-tf','--graph',
        str(assets/'graph.json'),'--task',str(task),'--history-dir',str(hist)],text=True))
    if mode=='regular':
        a,b=[r['coefficients'][k]['per_10pp'] for k in ('ELK1','SRF')]
        pred=r['contrasts'][-1]['predicted_rate']
        assert r['status']=='estimated' and all(isclose(u,v) for u,v in zip((a,b,pred),(.14,.10,1.48)))
        assert not set(r['contrasts'][-1]['sources'][1]) & set(r['coefficients']['ELK1']['sources'])
        print('合成验收：ELK1 %.2f，SRF %.2f / 10 个百分点；留出预测 %.2f'%(a,b,pred))
    elif mode=='collinear':
        assert r['status']=='only_joint_effect' and all(v is None for v in r['coefficients'].values())
        print('成比例：rank=1，只能约束联合效应')
    else:
        assert r['status']=='ill_conditioned'
        print('近共线：条件数 %.3g'%r['diagnostics']['condition_number'])

with tempfile.TemporaryDirectory() as tmp:
    for m in ('regular','collinear','near'): check(Path(tmp)/m,m)
