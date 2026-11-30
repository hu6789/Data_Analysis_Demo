"""将本轮额外的转录调节应用到起始请求，供后续资源核算。"""

from math import isfinite


def tune_transcription(request, tuning=None):
    """保留原始请求，在新结果中记录调参后的起始量。"""
    behavior_id = request["behavior_id"]
    if request["unit"] != "initiations":
        raise ValueError(f"{behavior_id}: 转录调参需要单位为 initiations 的请求")

    requested = request["requested_initiations"]
    if type(requested) not in (int, float) or not isfinite(requested) or requested < 0:
        raise ValueError(f"{behavior_id}: 原始起始请求必须是有限非负数")

    if tuning is None:
        factor = 1.0
        applied = None
    else:
        factor = tuning["factor"]
        if type(factor) not in (int, float) or not isfinite(factor) or factor < 0:
            raise ValueError(f"{behavior_id}: 转录调节因子必须是有限非负数")
        source = tuning.get("source")
        if not isinstance(source, str) or not source.strip():
            raise ValueError(f"{behavior_id}: 转录调节因子缺少来源")
        applied = dict(tuning)

    tuned = requested * factor
    if not isfinite(tuned):
        raise ValueError(f"{behavior_id}: 调参后的起始量超出数值范围")

    return {
        **request,
        "transcription_tuning": applied,
        "transcription_factor": factor,
        "tuning_formula": "tuned_initiations = requested_initiations * transcription_factor",
        "tuned_initiations": tuned,
    }
