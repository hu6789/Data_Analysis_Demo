"""实验时间单位换算，以及一阶降解下的保留比例计算。"""

from math import isfinite


SECONDS_PER_UNIT = {
    "s": 1,
    "min": 60,
    "h": 3600,
    "d": 86400,
}


def convert_time(value, from_unit, to_unit):
    """换算时间单位。允许负数，用于表示实验零点之前的采样时刻。"""
    for unit in (from_unit, to_unit):
        if unit not in SECONDS_PER_UNIT:
            raise ValueError(f"未知时间单位 {unit!r}，可用 s、min、h、d")

    if isinstance(value, bool):
        raise ValueError(f"时间值需要是有限数值，收到 {value!r}")
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(f"时间值需要是有限数值，收到 {value!r}") from error
    if not isfinite(number):
        raise ValueError(f"时间值需要是有限数值，收到 {value!r}")

    factor = SECONDS_PER_UNIT[from_unit] / SECONDS_PER_UNIT[to_unit]
    result = number * factor
    if not isfinite(result):
        raise ValueError("换算结果超出数值范围")
    return result


def retention_fraction(half_life, half_life_unit, *, elapsed, elapsed_unit):
    """按一阶降解，计算初始存量经过指定时长后剩余的比例。"""
    half_life_seconds = convert_time(half_life, half_life_unit, "s")
    elapsed_seconds = convert_time(elapsed, elapsed_unit, "s")

    if half_life_seconds <= 0:
        raise ValueError("半衰期必须大于零")
    if elapsed_seconds < 0:
        raise ValueError("经过时长不能为负数")

    return 2.0 ** (-elapsed_seconds / half_life_seconds)
