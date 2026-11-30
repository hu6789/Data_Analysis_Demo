"""将一条历史反应公式与 graph 参数、cell 初始状态配对。"""

import ast
from math import isfinite

from history_update.update import read_evidence


def _bind_number(entry, expected_unit, label, gaps):
    """检查一个带单位的数值，保留显式的零。"""
    if not isinstance(expected_unit, str) or not expected_unit.strip():
        gaps.append(f"{label}: 缺少期望单位")
        return None
    if not isinstance(entry, dict):
        gaps.append(f"{label}: 缺少数值记录")
        return None
    value = entry.get("value")
    if type(value) not in (int, float) or not isfinite(value):
        gaps.append(f"{label}: 需要有限数值")
        return None
    if entry.get("unit") != expected_unit:
        gaps.append(f"{label}: 期望单位 {expected_unit!r}，收到 {entry.get('unit')!r}")
        return None
    return dict(entry)


def assemble_reaction(reaction, cell, *, history_dir):
    """组装单条反应；缺少输入时列出具体缺口。"""
    evidence_id = reaction["formula_evidence_id"]
    record = read_evidence(evidence_id, history_dir=history_dir)
    if record["kind"] != "reaction_formula":
        raise ValueError(f"{evidence_id}: 需要反应公式记录")

    formula = record["fields"]
    if formula["reaction_id"] != reaction["id"]:
        raise ValueError(f"{reaction['id']}: 指定证据属于 {formula['reaction_id']}")

    expression = formula["rate_expression"]
    tree = ast.parse(expression, mode="eval")
    symbols = {node.id for node in ast.walk(tree) if isinstance(node, ast.Name)}
    states = reaction["state_bindings"]
    parameter_units = formula.get("parameter_units", {})
    parameters = reaction.get("parameters", {})
    stoichiometry = formula["stoichiometry"]
    gaps = []

    # 表达式中的催化物也需要有值，即使它的净化学计量为零。
    for symbol in sorted(symbols - set(states) - set(parameter_units)):
        gaps.append(f"{symbol}: 公式符号缺少状态映射或参数单位定义")
    for symbol in sorted(set(states) & set(parameter_units)):
        gaps.append(f"{symbol}: 同时被定义为状态和参数")
    for symbol in sorted(set(stoichiometry) - set(states)):
        gaps.append(f"{symbol}: 化学计量中的状态缺少映射")
    if not formula.get("rate_unit"):
        gaps.append("公式缺少通量单位 rate_unit")

    bound_states = {}
    for symbol, binding in states.items():
        state_id = binding["state_id"]
        initial = cell.get("initial_states", {}).get(state_id)
        value = _bind_number(initial, binding.get("unit"), state_id, gaps)
        if value is not None:
            bound_states[symbol] = {"state_id": state_id, "initial": value}

    bound_parameters = {}
    for symbol, unit in parameter_units.items():
        entry = _bind_number(parameters.get(symbol), unit, symbol, gaps)
        if entry is not None:
            bound_parameters[symbol] = entry
            if not entry.get("source"):
                gaps.append(f"{symbol}: 缺少所选参数的来源说明")

    return {
        "reaction_id": reaction["id"],
        "formula_evidence_id": evidence_id,
        "rate_expression": expression,
        "rate_unit": formula.get("rate_unit"),
        "stoichiometry": stoichiometry,
        "states": bound_states,
        "parameters": bound_parameters,
        "status": "missing_inputs" if gaps else "inputs_bound",
        "gaps": gaps,
    }
