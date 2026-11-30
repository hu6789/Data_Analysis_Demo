import json
import subprocess
from pathlib import Path

def history(gene):
    raw = subprocess.check_output(['python3', 'run.py', 'history', 'gene', gene,
                                   '--history-dir', 'history_batch01'], text=True)
    return [entry['record'] for entry in json.loads(raw)['entries']]

def series(records, context, quantity):
    result = {}
    for r in records:
        f = r['fields']
        if r['kind'] == 'observation' and (f.get('context_id'), f.get('quantity')) == (context, quantity):
            t = float(f['time'])
            if t in result:
                raise ValueError(f'Duplicate time: {context}, {quantity}, {t}')
            result[t] = r['value']
    return result

if __name__ == '__main__':
    print('gene   vector(0,30)   WT(0,30)   vector_fold   WT_fold   WT_fold/vector_fold')
    for gene in ('EGR1','FOS','EGR3'):
        records = history(gene)
        v,w = [series(records, 'G16_TKO_MEF_'+g, 'total_RNA_normalized_reads') for g in ('vector','WT')]
        if not all(0 in d and 30 in d and d[0] for d in (v,w)) or not v[30]:
            print(gene, 'missing comparable counts')
            continue
        a,b = v[30]/v[0], w[30]/w[0]
        print(f'{gene:5}  {v[0]:g},{v[30]:g}   {w[0]:g},{w[30]:g}   {a:.2f}   {b:.2f}   {b/a:.2f}')
    q = series(history('EGR1'), 'M16_TKO_MEF_WT_50', 'Egr1_mRNA_over_GAPDH_graph_estimate')
    print('EGR1 qPCR / GAPDH (figure estimates, no vector)')
    for t,value in sorted(q.items()):
        print(f'{t:g} min   ~{value:.2f}')
