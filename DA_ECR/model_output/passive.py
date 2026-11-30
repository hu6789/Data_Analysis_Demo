"""把 graph 指定的半衰期过程与本次选用的参数组装成 Passive 执行计划。"""

from copy import deepcopy
from math import isfinite


def _has_text(value):
    return isinstance(value, str) and bool(value.strip())


def build_passive_plan(declarations, selected_half_lives):
    """返回可执行的 processes 和需要展示的 gaps。

    declarations 来自 graph，是按声明顺序排列的列表。
    selected_half_lives 按过程 id 索引，由调用方按本次背景选定。
    """
    if not isinstance(declarations, list):
        raise ValueError("Passive 声明应为列表")
    if not isinstance(selected_half_lives, dict):
        raise ValueError("选用的半衰期应按过程 id 提供")

    processes = []
    gaps = []
    seen_ids = set()
    seen_states = set()

    for index, declaration in enumerate(declarations):
        if not isinstance(declaration, dict):
            raise ValueError(f"Passive 声明 [{index}] 应为对象")

        process_id = declaration.get("id")
        state_id = declaration.get("state_id")
        state_unit = declaration.get("state_unit")

        for name, value in (
            ("id", process_id),
            ("state_id", state_id),
            ("state_unit", state_unit),
        ):
            if not _has_text(value):
                raise ValueError(f"Passive 声明 [{index}] 缺少有效的 {name}")

        if process_id in seen_ids:
            raise ValueError(f"Passive 过程 id 重复：{process_id}")
        if state_id in seen_states:
            raise ValueError(f"同一状态重复声明半衰期衰减：{state_id}")
        seen_ids.add(process_id)
        seen_states.add(state_id)

        if process_id not in selected_half_lives:
            gaps.append({
                "id": process_id,
                "state_id": state_id,
                "reason": "missing_selected_half_life",
            })
            continue

        half_life = selected_half_lives[process_id]
        if not isinstance(half_life, dict):
            raise ValueError(f"{process_id} 的 half_life 应为对象")

        value = half_life.get("value")
        if (
            isinstance(value, bool)
            or not isinstance(value, (int, float))
            or not isfinite(value)
            or value <= 0
        ):
            raise ValueError(f"{process_id} 的半衰期必须是有限正数")

        for name in ("unit", "source"):
            if not _has_text(half_life.get(name)):
                raise ValueError(f"{process_id} 的 half_life 缺少有效的 {name}")

        if "evidence_id" in half_life and not _has_text(half_life["evidence_id"]):
            raise ValueError(f"{process_id} 的 evidence_id 为空")

        processes.append({
            "id": process_id,
            "state_id": state_id,
            "state_unit": state_unit,
            "half_life": deepcopy(half_life),
        })

    return {"processes": processes, "gaps": gaps}
