"""将一个条件对的实测中介物变化，接入一条局部线性转录响应公式。"""

from math import isfinite


def _finite(value):
    return type(value) in (int, float) and isfinite(value)


def predict_mediated_change(observation, calibration):
    """单个 gene、单个共享中介状态、单条下游边的一次预测。"""
    problems = []
    result = {
        "gene_id": observation.get("gene_id"),
        "upstream_tf_ids": list(observation.get("upstream_tf_ids", [])),
        "mediator_state": observation.get("mediator_state"),
        "observation_sources": list(observation.get("sources", [])),
        "calibration_sources": list(calibration.get("sources", [])),
        "issues": problems,
    }

    tfs = result["upstream_tf_ids"]
    if not tfs or any(not isinstance(tf, str) or not tf.strip() for tf in tfs):
        problems.append("缺少有效的上游 TF 身份")
    elif len(set(tfs)) != len(tfs):
        problems.append("同一上游 TF 重复出现")

    if observation.get("kind") != "measured_condition_contrast":
        problems.append("需要同一条件对的实测中介物读数")
    if calibration.get("kind") != "local_linear_rate_response":
        problems.append("需要明确的局部线性起始率标定")

    # 时间窗和读数性质分开核对。例如同为 0–10 min，轮末浓度和窗口均值不同。
    shared_keys = (
        "gene_id", "site", "mediator_state", "mediator_unit",
        "time_statistic", "window", "comparison_context",
    )
    for key in shared_keys:
        value = observation.get(key)
        if not value or value != calibration.get(key):
            problems.append(f"{key}: 缺失或不匹配")

    # comparison_context 定义共同实验背景；controls 明列需要保持可比的
    # 修饰、其他直接 TF 和资源等状态，数值与单位一同参与匹配。
    controls = observation.get("controls")
    if not isinstance(controls, dict) or controls != calibration.get("controls"):
        problems.append("controls: 受控状态或单位不匹配")

    if not result["observation_sources"] or not result["calibration_sources"]:
        problems.append("需要分别给出中介物读数和下游标定的来源")
    if calibration.get("output_unit") != "initiations/(copy*min)":
        problems.append("下游输出需要标定为每拷贝每分钟的起始率")

    x0 = observation.get("left_value")
    x1 = observation.get("right_value")
    slope = calibration.get("slope")
    lower = calibration.get("valid_min")
    upper = calibration.get("valid_max")
    if not all(_finite(v) for v in (x0, x1, slope, lower, upper)):
        problems.append("端点、斜率和标定范围需要有限数值")
    elif not lower < upper or not (lower <= x0 <= upper and lower <= x1 <= upper):
        problems.append("中介物端点超出局部标定范围")

    if problems:
        return dict(result, status="evidence_gap")

    delta_x = x1 - x0
    predicted = slope * delta_x
    if not _finite(delta_x) or not _finite(predicted):
        problems.append("路径计算超出有限数值范围")
        return dict(result, status="evidence_gap")

    return dict(
        result,
        status="path_prediction",
        mediator_values=[x0, x1],
        mediator_unit=observation["mediator_unit"],
        mediator_delta=delta_x,
        downstream_slope=slope,
        predicted_rate_change=predicted,
        rate_unit=calibration["output_unit"],
        individual_tf_contributions=None,
    )
