"""在一个已打开的 Gene 批次中，计算并暂存 A 类 TF 的修饰写入量。"""

from math import expm1, isfinite


def _fraction(value, name):
    if type(value) not in (int, float) or not isfinite(value) or not 0 <= value <= 1:
        raise ValueError(f"{name} 必须是 0 到 1 的有限比例")
    return value


def stage_mark_write(effect, state, *, tick_seconds):
    """读取批起点的占位与修饰比例，由调用方的 state.batch() 统一提交。"""
    gene_id = effect["gene_id"]
    mark_id = effect["mark_state_id"]
    occupancy_id = effect["occupancy_state_id"]
    if mark_id == occupancy_id:
        raise ValueError(f"{gene_id}: 占位和修饰需要各自的状态")

    if effect["formula_id"] != "first_order_mark_write":
        raise ValueError(f"{gene_id}: 未支持的修饰写入公式 {effect['formula_id']}")
    source = effect.get("source")
    if not isinstance(source, str) or not source.strip():
        raise ValueError(f"{gene_id}: 修饰写入公式缺少来源")

    rate = effect["write_rate_per_s"]
    if type(rate) not in (int, float) or not isfinite(rate) or rate < 0:
        raise ValueError(f"{gene_id}: write_rate_per_s 必须是有限非负数")
    if type(tick_seconds) not in (int, float) or not isfinite(tick_seconds) or tick_seconds <= 0:
        raise ValueError(f"{gene_id}: tick_seconds 必须是有限正数")

    mark = _fraction(state.read(mark_id, read_from="batch_start"), mark_id)
    occupancy = _fraction(state.read(occupancy_id, read_from="batch_start"), occupancy_id)

    # -expm1(-x) 等于 1-exp(-x)，在每轮写入很小时仍能保留精度。
    written_fraction = -expm1(-(rate * occupancy) * tick_seconds)
    delta = (1 - mark) * written_fraction
    state.add_delta(mark_id, delta)

    return {
        "stage": "gene",
        "effect_class": "A",
        "gene_id": gene_id,
        "formula_id": effect["formula_id"],
        "formula": "delta = (1 - mark) * (1 - exp(-k * occupancy * dt))",
        "source": source,
        "evidence_id": effect.get("evidence_id"),
        "mark_state_id": mark_id,
        "occupancy_state_id": occupancy_id,
        "occupancy": occupancy,
        "write_rate_per_s": rate,
        "elapsed_s": tick_seconds,
        "mark_before": mark,
        "delta": delta,
    }
