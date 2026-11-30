"""从 gene 历史中整理可比较的 TF 扰动观测。"""

from history_update.update import list_evidence_ids, read_evidence


def collect_tf_groups(gene, *, context_id, comparison_id, quantity,
                      scale_id, unit, history_dir):
    """按实验明确扰动的 TF 集合分组，保留各个重复及其证据编号。"""
    selection = {
        "object_id": gene,
        "context_id": context_id,
        "comparison_id": comparison_id,
        "quantity": quantity,
        "scale_id": scale_id,
        "unit": unit,
    }
    for field, value in selection.items():
        if not isinstance(value, str) or not value.strip():
            raise ValueError(f"选材条件 {field} 需要明确的标识")

    groups = {}
    issues = []
    ids = list_evidence_ids(object_kind="gene", object_id=gene, history_dir=history_dir)
    for evidence_id in ids:
        record = read_evidence(evidence_id, history_dir=history_dir)
        fields = record["fields"]
        if record["kind"] != "observation":
            continue
        if any(fields.get(field) != value for field, value in selection.items()):
            continue

        factors = fields.get("perturbed_tfs")
        if not isinstance(factors, list):
            issues.append({"evidence_id": evidence_id, "reason": "缺少明确的 TF 扰动列表"})
            continue
        if any(not isinstance(tf, str) or not tf.strip() for tf in factors):
            issues.append({"evidence_id": evidence_id, "reason": "TF 标识为空或格式错误"})
            continue

        names = [tf.strip() for tf in factors]
        if len(set(names)) != len(names):
            issues.append({"evidence_id": evidence_id, "reason": "同一扰动列表重复列出 TF"})
            continue
        if record.get("value") is None:
            issues.append({"evidence_id": evidence_id, "reason": "观测缺少数值"})
            continue

        # 顺序不同的 [ELK1, ATF5] 和 [ATF5, ELK1] 属于同一组合。
        key = tuple(sorted(names))
        groups.setdefault(key, []).append({
            "evidence_id": evidence_id,
            "value": record["value"],
        })

    return {
        "selection": selection,
        "groups": [
            {"perturbed_tfs": list(key), "observations": groups[key]}
            for key in sorted(groups, key=lambda key: (len(key), key))
        ],
        "issues": issues,
    }


def compare_tf_effects(grouped, tf_a, tf_b):
    """在指定读数尺度上，计算两个 TF 的组均值与描述性加和对比。"""
    from statistics import mean

    if not all(isinstance(tf, str) and tf.strip() for tf in (tf_a, tf_b)):
        raise ValueError("请指定两个有效的 TF 名称")
    tf_a, tf_b = tf_a.strip(), tf_b.strip()
    if tf_a == tf_b:
        raise ValueError("双 TF 比较需要两个不同的 TF")

    conditions = {
        (): "control",
        (tf_a,): "a_only",
        (tf_b,): "b_only",
        tuple(sorted((tf_a, tf_b))): "both",
    }
    summaries = {}
    for group in grouped["groups"]:
        label = conditions.get(tuple(sorted(group["perturbed_tfs"])))
        if label is None:
            continue
        observations = group["observations"]
        summaries[label] = {
            "mean": mean(obs["value"] for obs in observations),
            "count": len(observations),
            "evidence_ids": [obs["evidence_id"] for obs in observations],
        }

    # 每个差值只依赖列出的组；缺一组不会挡住其余可算的差值。
    formulas = {
        "a_vs_control": {"a_only": 1, "control": -1},
        "b_vs_control": {"b_only": 1, "control": -1},
        "both_vs_control": {"both": 1, "control": -1},
        "b_given_a": {"both": 1, "a_only": -1},
        "a_given_b": {"both": 1, "b_only": -1},
        "additive_interaction": {"both": 1, "a_only": -1, "b_only": -1, "control": 1},
    }
    contrasts = {}
    for name, weights in formulas.items():
        missing = [label for label in weights if label not in summaries]
        value = None
        evidence_ids = []
        if not missing:
            value = sum(weight * summaries[label]["mean"] for label, weight in weights.items())
            for label in weights:
                evidence_ids.extend(summaries[label]["evidence_ids"])
        contrasts[name] = {
            "value": value,
            "weights": weights,
            "missing_groups": missing,
            "evidence_ids": evidence_ids,
        }

    return {
        "selection": grouped["selection"],
        "tf_a": tf_a,
        "tf_b": tf_b,
        "group_summaries": summaries,
        "contrasts": contrasts,
        "selection_issues": grouped["issues"],
    }


def predict_additive_pair(comparison):
    """用对照和两个单扰动组预测双扰动；有双扰动观测时另行核对。"""
    groups = comparison["group_summaries"]
    required = ("control", "a_only", "b_only")
    missing = [name for name in required if name not in groups]

    result = {
        "kind": "candidate_prediction",
        "formula": "mean(a_only) + mean(b_only) - mean(control)",
        "selection": comparison["selection"],
        "tf_a": comparison["tf_a"],
        "tf_b": comparison["tf_b"],
        "assumption": "两个扰动的效应在所选读数尺度上相加",
        "status": "missing_inputs" if missing else "predicted",
        "missing_groups": missing,
        "predicted_value": None,
        "prediction_sources": {},
        "observed_check": None,
        "selection_issues": comparison["selection_issues"],
    }
    if missing:
        return result

    predicted = groups["a_only"]["mean"] + groups["b_only"]["mean"] - groups["control"]["mean"]
    result["predicted_value"] = predicted
    result["prediction_sources"] = {
        name: list(groups[name]["evidence_ids"]) for name in required
    }

    if "both" in groups:
        observed = groups["both"]["mean"]
        result["observed_check"] = {
            "observed_mean": observed,
            "residual_observed_minus_predicted": observed - predicted,
            "evidence_ids": list(groups["both"]["evidence_ids"]),
        }
    return result
