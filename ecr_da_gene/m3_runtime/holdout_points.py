from shared.contracts import number, require
from shared.io import read_json
from .conditional_replay import BRANCHES, TIMES
from .stages.resource import output


def predict(folder):
    path = folder / "prediction_6h.json"
    source = read_json(path)
    require(source["held_out"] == "6H" and tuple(source["RNA_training_times"]) == TIMES,
            "unexpected training or holdout times")
    branches = {}
    for name in BRANCHES:
        row = source["branches"][name]
        b1 = number(row["B1_proxy_6h"])
        dr = number(row["DR_locked"])
        require(min(b1, dr) >= 0, "negative relative factor")
        branches[name] = dict(ATAC_feature=row["ATAC_feature"], B1_proxy_6h=b1, DR_locked=dr,
                              predicted_Y_6h=output(b1, dr), baseline_Y_if_DR_1=output(b1, 1))
    return dict(source=str(path), held_out="6H", RNA_training_times=list(TIMES),
                DR_rule=source["DR_rule"], branches=branches,
                unknown=dict(E6=None, R=None, between_point_update=None))


def score(folder):
    prediction_path = folder / "m3_prediction_6h.json"
    observed_path = folder / "score_6h.json"
    prediction = read_json(prediction_path)
    require(prediction["held_out"] == "6H", "unexpected prediction time")
    observed = number(read_json(observed_path)["observed_Y_6h"])
    branches = {}
    for name in BRANCHES:
        row = prediction["branches"][name]
        branches[name] = dict(row, absolute_error=abs(number(row["predicted_Y_6h"]) - observed),
                              baseline_absolute_error=abs(number(row["baseline_Y_if_DR_1"]) - observed))
    return dict(prediction, prediction_file=str(prediction_path), observation_file=str(observed_path),
                observed_Y_6h=observed, branches=branches)
