"""Run with python3 run_replay.py ~/DA_ECR NEW_OUTPUT_DIRECTORY."""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
cli = Path(sys.argv[1]).resolve() / "run.py"
dest = Path(sys.argv[2]).resolve()
dest.mkdir(parents=True, exist_ok=False)
hist = dest / "history"
def run(*args):
    result = subprocess.run([sys.executable, str(cli), *map(str,args)], check=True, text=True, stdout=subprocess.PIPE)
    return result.stdout
def save(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, indent=2))
def records(path):
    with path.open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))
for table in sorted((root/"input").glob("*.tsv")):
    print(run("ingest", table, "--spec", table.with_suffix(".spec.json"), "--history-dir", hist).strip())
history = {}
for gene in ["EGR1", "FOS"]:
    entries=json.loads(run("history","gene",gene,"--history-dir",hist))["entries"]
    history[gene] = {}
    for entry in entries:
        rec=entry["record"]
        fields=rec["fields"]
        if fields["context_id"]=="G17_WT_MEF_timecourse":
            history[gene].setdefault(fields["quantity"],{})[int(fields["time"])]=(rec["value"],entry["evidence_id"])
graph=dict(graph_id="TPA_mark_fold_replay",nodes=[],edges=[],genes=[],reactions=[])
cell=dict(cell_id="WT_MEF_relative_baseline",context_id="G17_WT_MEF_timecourse",graph_id=graph["graph_id"],initial_states={})
for mark,points in history["EGR1"].items():
    target=[points[t][0]/points[0][0]-1 for t in [5,15]]
    def fit(k):
        h=[-math.expm1(-k*t) for t in [5,15]]
        amp=sum(x*y for x,y in zip(h,target))/sum(x*x for x in h)
        return sum((amp*x-y)**2 for x,y in zip(h,target)),amp
    k=min((10**(-4+i*5/10000) for i in range(10001)),key=lambda k:fit(k)[0])
    amp=fit(k)[1]
    table=dest/(mark+".tsv")
    table.write_text("reaction_id\trate_expression\tstoichiometry\n"+mark+'\tk * (1 + A - Y)\t{"Y": 1}\n')
    spec=dict(kind="reaction_formula",columns={key:key for key in ["reaction_id","rate_expression","stoichiometry"]},metadata=dict(rate_unit="fold/min",parameter_units=dict(k="1/min",A="fold"),source="Empirical step response fitted to Egr1 at 0,5,15 min"),objects=[dict(kind="edge",field="reaction_id")])
    save(table.with_suffix(".spec.json"),spec)
    run("ingest",table,"--spec",table.with_suffix(".spec.json"),"--history-dir",hist)
    fid=json.loads(run("history","edge",mark,"--history-dir",hist))["entries"][0]["evidence_id"]
    graph["nodes"].append({"id":mark})
    graph["reactions"].append(dict(id=mark,formula_evidence_id=fid,state_bindings=dict(Y=dict(state_id=mark,unit="fold")),parameters={name:dict(value=value,unit=unit,source="EGR1 training evidence: "+",".join(points[t][1] for t in [0,5,15])) for name,value,unit in [("k",k,"1/min"),("A",amp,"fold")]}))
    cell["initial_states"][mark]=dict(value=1,unit="fold")
graph["node_batches"]=[[r["id"] for r in graph["reactions"]]]
save(dest/"graph.json",graph);save(dest/"cell.json",cell)
print(run("export",dest/"graph.json",dest/"cell.json","--history-dir",hist,"--run-dir",dest))
print(run("simulate",dest,"--ticks",1800,"--duration",1,"--time-unit","s"))
trace=json.loads((dest/"results/node_trace.json").read_text())
assert len(trace["ticks"])==1800 and json.loads((dest/"model/assembled.json").read_text())["assembly_status"]=="assembled"
with (dest/"comparison.tsv").open("w") as out:
    writer=csv.writer(out,delimiter="\t")
    writer.writerow(["gene","mark","min","role","observed_fold","DA_fold","signed_error_pct","obs_evidence_id"])
    for gene,marks in history.items():
        for mark,points in marks.items():
            for t,(value,eid) in sorted(points.items()):
                pred=(trace["initial_state"] if t==0 else trace["ticks"][t*60-1]["end_state"])[mark]
                obs=value/points[0][0]
                writer.writerow([gene,mark,t,"baseline" if t==0 else "train" if gene=="EGR1" and t in [5,15] else "holdout",obs,pred,100*(pred/obs-1),eid])
