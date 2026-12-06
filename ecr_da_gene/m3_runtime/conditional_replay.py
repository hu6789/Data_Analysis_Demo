from math import isclose, fsum
from shared.contracts import number, require
from shared.io import read_rows
from m2_inference.history import record, load
from .stages.resource import output

TIMES = ("NT", "0.5H", "1H", "2H")
BRANCHES = ("promoter_ATAC", "SRR107_ATAC")


def replay_points(folder, history):
    observed = folder / "observed_signals.tsv"
    inverse = folder / "conditional_inverse.tsv"
    groups = {}
    for line, row in read_rows(observed, ["measurement","time","rep","normalized_count","source_file","source_line","feature_id"]):
        group = groups.setdefault((row["measurement"], row["time"]), {})
        require(row["rep"] not in group, "duplicate observed replicate")
        group[row["rep"]] = dict(row, observed_line=line)

    def relative(measure, time):
        rows = groups[measure,time]
        baseline = groups[measure,"NT"]
        require(rows.keys() == baseline.keys(), "replicate mismatch")
        denominator = fsum(number(r["normalized_count"]) for r in baseline.values())
        require(denominator > 0, "zero NT baseline")
        return fsum(number(r["normalized_count"]) for r in rows.values()) / denominator

    points = {}
    for line, row in read_rows(inverse, ["time","RNA_rel"]):
        require(row["time"] not in points, "duplicate inverse time")
        points[row["time"]] = line, row
    require(set(points) == set(TIMES), "expected NT, 0.5H, 1H, 2H")
    reports = {}
    for branch in BRANCHES:
        rule = dict(status="combined_only", branch=branch, assumption="relative B1 proportional to "+branch,
                    inverse_source=str(inverse), observation_source=str(observed), points=[])
        for time in TIMES:
            line, row = points[time]
            b1 = relative(branch,time)
            y = relative("Sox2_RNA",time)
            require(isclose(b1,number(row[branch+"_rel"])) and isclose(y,number(row["RNA_rel"])),
                    f"aggregate mismatch at {branch} {time}")
            dr = number(row["DR_if_B1_proportional_to_"+branch])
            evidence = {m:{t:groups[m,t] for t in dict.fromkeys(("NT",time))}
                        for m in (branch,"Sox2_RNA")}
            rule["points"].append(dict(time=time, B1=b1, DR=dr, observed=y,
                                       inverse_line=line, evidence=evidence))
        key = record(rule,history)
        locked = load(history,key)
        trace = []
        for point in locked["points"]:
            y = output(point["B1"],point["DR"])
            trace.append(dict(point, replayed=y, residual=y-point["observed"]))
        reports[branch] = dict(history_version=key, assumption=locked["assumption"],trace=trace)
    return dict(mode="observed_point_replay", observed_source=str(observed), inverse_source=str(inverse),
                aggregation="sum(normalized_count) / sum(NT normalized_count) across matched replicates",
                unknown=dict(E6=None,R=None,between_point_update=None), branches=reports)
