"""在相邻两轮之间交接同一 cell 的分子状态。"""

from math import isfinite


def _unit(item, name):
    unit = item.get("unit") if isinstance(item, dict) else None
    if not isinstance(unit, str) or not unit.strip():
        raise ValueError(f"{name}: 需要明确的状态单位")
    return unit


def _value(value, name):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError(f"{name}: 状态值需要是有限数值")
    return value


def prepare_handoff(source, target, *, end_state, retained):
    """依据上一轮末值准备下一轮活动状态、暂存状态及逐项交接记录。"""
    if source["cell_id"] != target["cell_id"]:
        raise ValueError("切换模型的 cell_id 不一致")
    if source.get("context_id") != target.get("context_id"):
        raise ValueError("切换模型的 context_id 不一致")

    old = source["initial_states"]
    new = target["initial_states"]
    if set(end_state) != set(old):
        missing = sorted(set(old) - set(end_state))
        extra = sorted(set(end_state) - set(old))
        raise ValueError(f"轮末活动状态与源模型不一致：缺少 {missing}，多出 {extra}")
    overlap = sorted(set(old) & set(retained))
    if overlap:
        raise ValueError(f"状态同时出现在活动区和暂存区：{overlap}")

    entry = target.get("handoff_initial_states", {})
    if not isinstance(entry, dict):
        raise ValueError("handoff_initial_states 需要是按状态名索引的对象")
    unknown = sorted(set(entry) - set(new))
    if unknown:
        raise ValueError(f"入场声明指向目标模型未定义的状态：{unknown}")

    reserve = {
        name: {"value": _value(item.get("value"), name), "unit": _unit(item, name)}
        for name, item in retained.items()
    }
    active = {}
    steps = []

    for name in sorted(old.keys() - new.keys()):
        value = _value(end_state[name], name)
        unit = _unit(old[name], name)
        reserve[name] = {"value": value, "unit": unit}
        steps.append({"state_id": name, "action": "retain", "value": value, "unit": unit})

    for name in sorted(new):
        target_unit = _unit(new[name], name)
        if name in old:
            origin_unit = _unit(old[name], name)
            value = _value(end_state[name], name)
            action = "inherit"
        elif name in reserve:
            item = reserve.pop(name)
            origin_unit, value = item["unit"], item["value"]
            action = "restore"
        else:
            if name not in entry:
                raise ValueError(f"{name}: 首次进入该 cell，缺少 handoff_initial_states 入场值")
            item = entry[name]
            origin_unit = _unit(item, name)
            value = _value(item.get("value"), name)
            action = "initialize"

        if origin_unit != target_unit:
            raise ValueError(f"{name}: 交接单位冲突，来源 {origin_unit}，目标 {target_unit}")
        active[name] = value
        steps.append({
            "state_id": name, "action": action, "value": value, "unit": target_unit,
        })

    return {"active": active, "retained": reserve, "steps": steps}
