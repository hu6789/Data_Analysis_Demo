"""在四组匹配条件下计算两个 TF 对修饰净变化率的交互对比。"""

from .local_contrasts import compare_mark_rates


def compare_mark_interaction(corners, *, tf1, tf2, tf_units):
    """corners 的键为 low_low、high_low、low_high、high_high。"""
    if tf1 == tf2 or tf1 not in tf_units or tf2 not in tf_units:
        raise ValueError("请指定两个不同且单位已定义的 TF")

    names = ("low_low", "high_low", "low_high", "high_high")
    unknown = sorted(set(corners) - set(names))
    if unknown:
        raise ValueError(f"未知四组条件名：{unknown}")

    edges = (
        ("tf1_at_tf2_low",  "low_low",  "high_low",  tf1),
        ("tf1_at_tf2_high", "low_high", "high_high", tf1),
        ("tf2_at_tf1_low",  "low_low",  "low_high",  tf2),
        ("tf2_at_tf1_high", "high_low", "high_high", tf2),
    )
    result = {
        "quantity": "mark_net_change_rate_interaction",
        "tf1": tf1, "tf2": tf2,
        "missing_conditions": [name for name in names if name not in corners],
        "contrasts": {}, "issues": [],
    }

    # 缺一个角时仍保留能够计算的边，以及每条边自己的读数和来源。
    for label, start, end, expected_tf in edges:
        if start not in corners or end not in corners:
            continue
        contrast = compare_mark_rates(corners[start], corners[end], tf_units=tf_units)
        result["contrasts"][label] = contrast
        if contrast["status"] != "single_input_contrast":
            result["issues"].append({"edge": label, "reason": contrast["status"]})
        elif contrast["input_id"] != expected_tf:
            result["issues"].append({"edge": label, "reason": "wrong_input_changed"})
        elif contrast["inputs"][expected_tf]["delta"] <= 0:
            result["issues"].append({"edge": label, "reason": "high_must_exceed_low"})

    if result["issues"]:
        return dict(result, status="design_gap")
    if result["missing_conditions"]:
        return dict(result, status="missing_conditions")

    c = result["contrasts"]
    for tf, low, high in (
        (tf1, "tf1_at_tf2_low", "tf1_at_tf2_high"),
        (tf2, "tf2_at_tf1_low", "tf2_at_tf1_high"),
    ):
        if c[low]["inputs"][tf]["values"] != c[high]["inputs"][tf]["values"]:
            result["issues"].append({"input_id": tf, "reason": "different_levels"})
    if result["issues"]:
        return dict(result, status="design_gap")

    low = c["tf2_at_tf1_low"]
    high = c["tf2_at_tf1_high"]
    interaction = high["delta_rate"] - low["delta_rate"]
    span1 = c["tf1_at_tf2_low"]["inputs"][tf1]["delta"]
    span2 = low["inputs"][tf2]["delta"]
    rate_unit = low["rate_unit"]
    return dict(
        result, status="contrast_available",
        interaction=interaction, interaction_unit=rate_unit,
        normalized_interaction=interaction / span1 / span2,
        normalized_unit=f"({rate_unit})/({tf_units[tf1]})/({tf_units[tf2]})",
    )
