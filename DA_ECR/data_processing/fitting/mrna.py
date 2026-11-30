"""由区间两端的成熟 mRNA 丰度估计恒定生成速率。"""

from math import expm1, isfinite, log

from ..time import convert_time, retention_fraction


def _abundance(value):
    """读取非负、有限的线性丰度。"""
    if isinstance(value, bool):
        raise ValueError(f"丰度需要是非负有限数值，收到 {value!r}")
    try:
        number = float(value)
    except (TypeError, ValueError, OverflowError) as error:
        raise ValueError(f"丰度需要是非负有限数值，收到 {value!r}") from error
    if not isfinite(number) or number < 0:
        raise ValueError(f"丰度需要是非负有限数值，收到 {value!r}")
    return number


def estimate_mrna_production(start, end, *, elapsed, elapsed_unit,
                             half_life, half_life_unit, abundance_unit):
    """假设区间内生成速率恒定、损失为一阶降解，输出每小时速率。"""
    start = _abundance(start)
    end = _abundance(end)
    if not isinstance(abundance_unit, str) or not abundance_unit.strip():
        raise ValueError("请注明丰度单位或相对尺度")

    hours = convert_time(elapsed, elapsed_unit, "h")
    half_life_hours = convert_time(half_life, half_life_unit, "h")
    if hours <= 0:
        raise ValueError("两个观测点之间的时长必须大于零")

    retained = retention_fraction(
        half_life_hours, "h", elapsed=hours, elapsed_unit="h"
    )
    loss_rate = log(2) / half_life_hours
    lost_fraction = -expm1(-loss_rate * hours)
    effective_hours = lost_fraction / loss_rate

    # 对很短的区间，先求丰度差可减少相近大数相减造成的误差。
    surviving_new = (end - start) + start * lost_fraction
    if retained < 0.5:
        surviving_new = end - start * retained

    rate = surviving_new / effective_hours
    compatible = rate >= 0
    return {
        "quantity": "mature_mrna_constant_production_rate_estimate",
        "value": rate if compatible else None,
        "unit": f"{abundance_unit}/h",
        "status": "estimated" if compatible else "incompatible_with_assumptions",
        "signed_rate": rate,
        "retained_fraction": retained,
        "elapsed_hours": hours,
        "half_life_hours": half_life_hours,
        "assumptions": ["constant_production", "first_order_loss"],
    }
