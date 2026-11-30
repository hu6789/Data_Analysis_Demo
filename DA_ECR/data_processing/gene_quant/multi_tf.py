"""Read-only two-TF conditional fit for a declared graph requirement."""
import json
import math
import re
from pathlib import Path

RATE = "initiations/(copy*min)"
OCC = "window_mean_site_occupancy"
J = "initiation_rate_per_copy"


def indexed(directory, task):
    from history_update.update import list_evidence_ids, read_evidence
    objects = Path(directory) / "objects" / "gene"
    ids = set()
    for p in sorted(objects.iterdir()) if objects.is_dir() else []:
        if p.is_dir():
            ids.update(list_evidence_ids(object_kind="gene", object_id=p.name,
                                         history_dir=directory))
    rows = []
    for eid in sorted(ids):
        r = read_evidence(eid, history_dir=directory)
        if r["kind"] == "observation" and task["source_directory"] in Path(r["source_file"]).parts[:-1]:
            rows.append((eid, r))
    return rows


def tokens(fields, keys, pattern):
    matches = set()
    for key in keys:
        matches.update(x.upper() for x in re.findall(pattern, str(fields.get(key, "")), re.I))
    return matches


def raw_endpoint(r, task, names):
    f = r["fields"]
    panel = tokens(f, task["panel_fields"], r"(?<![0-9])4[CD](?![A-Za-z0-9])")
    condition = tokens(f, task["condition_fields"], r"si(?:NT|SRF|ELK1)(?![A-Za-z0-9])")
    tf = tokens(f, task["antibody_fields"], r"(?<![A-Za-z0-9])(?:ELK[- ]?1|SRF)(?![A-Za-z0-9])")
    if not tf:
        tf = tokens(f, ["quantity"], r"(?:^|_)(ELK1|SRF)(?:_|$)")
    tf = {x.replace("-", "").replace(" ", "") for x in tf}
    if len(panel) == len(condition) == len(tf) == 1:
        return [panel.pop(), condition.pop(), tf.pop()]
    return None


def fit(graph, task, rows):
    gene = task["gene"]
    g, = [g for g in graph["genes"] if g["id"] == gene]
    req, = [r for r in g["requirements"] if r["id"] == task["requirement"]]
    edges = [next(e for e in graph["edges"] if e["id"] == i) for i in req["tf_effect_edges"]]
    names = [e["source"] for e in edges]
    if (len(set(names)) != 2 or len(edges) != 2 or graph["graph_id"] != task["graph_id"]
            or req["combination_rule"] != "additive_rate_changes"
            or set(req["input_edges"]) != set(req["tf_effect_edges"])
            or any(e["target"] != gene or e["kind"] != "node-gene" for e in edges)):
        raise ValueError("graph 与双 TF 任务不匹配")
    data = [(i,r) for i,r in rows if r["fields"].get("object_id") == gene]
    report = dict(gene=gene, graph_id=graph["graph_id"], source_directory=task["source_directory"],
                  batch_count=len(rows), gene_count=len(data), status="insufficient_evidence",
                  coefficients=dict.fromkeys(names), GeneBase="unestimated",
                  assumption="局部加和；按各 panel 的匹配对照作差",
                  context=task.get("scope"), raw=[], contrasts=[], gaps=[])
    raw_cells = {}
    for eid,r in data:
        f = r["fields"]
        key = raw_endpoint(r, task, names)
        record = dict(evidence_id=eid, value=r.get("value"), raw_value=r.get("raw_value"),
                      unit=f.get("unit"), panel_condition_antibody=key, fields=f,
                      source_file=r["source_file"], source_line=r.get("source_line"))
        report["raw"].append(record)
        if key:
            raw_cells.setdefault(tuple(key), []).append(eid)
    report["panel_pairs"]=[]
    if task.get("expect_endpoint_panels"):
        report["expected_counts"]={"batch":16,"gene":8}
        if (len(rows),len(data)) != (16,8):
            report["gaps"].append({"reason":"batch05_inventory_differs","actual":[len(rows),len(data)]})
        for c in task["contrasts"]:
            arms={}
            for cond in (c["control"],c["treated"]):
                arms[cond]={name:[{"evidence_id":r["evidence_id"],"value":r["value"],"unit":r["unit"]}
                                  for r in report["raw"] if r["panel_condition_antibody"]==[c["panel"],cond.upper(),name]]
                            for name in names}
            report["panel_pairs"].append({"panel":c["panel"],"matched_arms":arms})
        for c in task["contrasts"]:
            for cond in (c["control"],c["treated"]):
                for name in names:
                    key=(c["panel"],cond.upper(),name)
                    if len(raw_cells.get(key,[])) != 1:
                        report["gaps"].append({"endpoint_cell":key,"matches":raw_cells.get(key,[])})
    train, hold = [], []
    for c in task["contrasts"]:
        points=[]
        for cond in (c["control"], c["treated"]):
            values, ids = [], []
            scope=task.get("scope",{})
            for edge in edges+[None]:
                matching=[]
                for eid,r in data:
                    f=r["fields"]
                    if (f.get("panel") != c["panel"] or f.get("condition_id") != cond
                            or not all(scope.get(k) and f.get(k)==scope[k] for k in
                                       ("context_id","site","window","mark_condition","resource_condition"))):
                        continue
                    if edge:
                        if not (f.get("quantity")==OCC and f.get("tf_id")==edge["source"]
                                and f.get("state_id")==edge["source_state"]
                                and f.get("unit")=="occupancy_fraction"):
                            continue
                    elif f.get("quantity")!=J or f.get("unit")!=RATE:
                        continue
                    v=r.get("value")
                    if type(v) in (float,int) and math.isfinite(v) and v>=0 and (not edge or v<=1):
                        matching.append((eid,v))
                if len(matching)!=1:
                    report["gaps"].append(dict(panel=c["panel"],condition=cond,
                        required=(edge["source"]+" window_mean_site_occupancy" if edge else J),
                        compatible_ids=[i for i,v in matching]))
                else:
                    eid,v=matching[0]; values.append(v); ids.append(eid)
            points.append((values,ids))
        if all(len(p[0])==3 for p in points):
            a,b=[p[0] for p in points]
            delta=[v-u for u,v in zip(a,b)]
            row=dict(panel=c["panel"],control=c["control"],treated=c["treated"],role=c["role"],
                     control_values=a,treated_values=b,delta=delta,sources=[p[1] for p in points])
            report["contrasts"].append(row)
            if c["role"] not in ("fit","holdout"): raise ValueError("未知用途")
            (train if c["role"]=="fit" else hold).append(row)
    for k in ("mark_condition","resource_condition"):
        if not task.get("scope",{}).get(k):
            report["gaps"].append({"missing_control_evidence":k})
    if len(train)<2 or any(c["role"]=="fit" for c in task["contrasts"] if
            not any(r["panel"]==c["panel"] and r["treated"]==c["treated"] for r in train)):
        return report

    training_sources={i for r in train for ids in r["sources"] for i in ids}
    if any(training_sources.intersection(r["sources"][1]) for r in hold):
        raise ValueError("留出扰动的观测已用于训练")
    import numpy as np
    x=np.array([r["delta"][:2] for r in train]); y=np.array([r["delta"][2] for r in train])
    k,_,rank,s=np.linalg.lstsq(x,y,rcond=None)
    condition=float(s[0]/s[-1]) if rank==2 else None
    report["diagnostics"]=dict(rank=int(rank),singular_values=s.tolist(),condition_number=condition,
                               training_rows=len(train))
    if rank<2:
        report["status"]="only_joint_effect"; return report
    report["status"]="ill_conditioned" if condition>task["condition_warning"] else "estimated"
    report["diagnostics"]["warning_threshold"]=task["condition_warning"]
    report["diagnostics"]["fit_residuals"]=(y-x@k).tolist()
    for j,(edge,v) in enumerate(zip(edges,k)):
        levels=[r[key][j] for r in train for key in ("control_values","treated_values")]
        report["coefficients"][edge["source"]]=dict(edge_id=edge["id"],state_id=edge["source_state"],
            value=float(v),per_10pp=float(v)*0.1,unit=RATE+"/occupancy_fraction",
            training_range=[min(levels),max(levels)], sources=sorted({i for r in train for ids in r["sources"] for i in ids}))
    for r in hold:
        r["predicted_rate"]=r["control_values"][2]+float(np.dot(r["delta"][:2],k))
        r["residual"]=r["treated_values"][2]-r["predicted_rate"]
    return report


def cli(graph,task,history_dir):
    t=json.loads(Path(task).read_text())
    print(json.dumps(fit(json.loads(Path(graph).read_text()),t,indexed(history_dir,t)),
                     ensure_ascii=False,indent=2,allow_nan=False))
