"""在明确指定的实验来源和背景内，并列两种条件汇总读数。"""

from decimal import Decimal, InvalidOperation


def _time_seconds(fields):
    # 用整数秒换算因子，避免先对 1/60 取近似值再匹配端点。
    factors = {"s": 1, "min": 60, "h": 3600, "d": 86400}
    unit = fields.get("time_unit")
    if unit not in factors:
        raise ValueError("时间单位缺失或不支持")
    try:
        value = Decimal(str(fields.get("time")))
    except InvalidOperation:
        raise ValueError("采样时间缺失或无效")
    if not value.is_finite():
        raise ValueError("采样时间必须有限")
    return value * factors[unit]


def pair_condition_readouts(inventory, *, source, context_id, left, right,
                            condition_fields):
    """condition_fields 显式指定本实验需要一致的字段，例如转录本和扰动。"""
    if not source or not context_id or not left or not right or left == right:
        raise ValueError("请指定来源、背景和两种不同的测量性质")
    keys = tuple(condition_fields)
    if not keys or len(keys) != len(set(keys)):
        raise ValueError("请指定无重复的条件字段")

    buckets = {}
    unresolved = []
    for group in inventory["observation_groups"]:
        quantity = group["quantity"]
        if group["context_id"] != context_id or quantity not in (left, right):
            continue
        side = "left" if quantity == left else "right"
        for row in group["records"]:
            fields = row["fields"]
            if fields.get("source") != source:
                continue

            missing = [k for k in keys if fields.get(k) in (None, "")]
            try:
                if missing:
                    raise ValueError("缺少条件字段：" + ", ".join(missing))
                seconds = _time_seconds(fields)
            except ValueError as exc:
                unresolved.append({"side": side, "record": row, "reason": str(exc)})
                continue

            key = (seconds, tuple(fields[k] for k in keys))
            bucket = buckets.setdefault(key, {"left": [], "right": []})
            bucket[side].append(row)

    pairs = []
    for (seconds, values), sides in sorted(buckets.items()):
        issues = []
        for side, records in sides.items():
            if not records:
                issues.append(side + ": missing_record")
            elif len(records) > 1:
                issues.append(side + ": multiple_records")
            elif records[0]["value"] is None:
                issues.append(side + ": missing_value")
        pairs.append({
            "time_s": float(seconds),
            "condition": dict(zip(keys, values)),
            "status": "needs_review" if issues else "condition_matched",
            "issues": issues,
            **sides,
        })

    return {
        "gene_id": inventory["gene_id"], "source": source, "context_id": context_id,
        "left_quantity": left, "right_quantity": right,
        "pairing_level": "condition_summary",
        "pairs": pairs, "unresolved": unresolved,
    }
