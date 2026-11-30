"""读取 lineage 路线定义，校验引用，并按阶段建立直接下游索引。"""

import json
from pathlib import Path


def _text(value, location):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{location} 需要非空文本")
    return value


def _index(document, section):
    rows = document.get(section)
    if not isinstance(rows, list):
        raise ValueError(f"{section} 需要是列表")

    index = {}
    for number, row in enumerate(rows):
        location = f"{section}[{number}]"
        if not isinstance(row, dict):
            raise ValueError(f"{location} 需要是对象")
        item_id = _text(row.get("id"), f"{location}.id")
        if item_id in index:
            raise ValueError(f"{section} 出现重复 id：{item_id}")
        index[item_id] = row
    return index


class LineageDefinition:
    """单次运行使用的路线定义；构建时解析引用，查询时只看一步。"""

    def __init__(self, document):
        if not isinstance(document, dict):
            raise ValueError("lineage 文件顶层需要是对象")

        self.version = _text(document.get("version"), "version")
        self.types = _index(document, "types")
        self.stages = _index(document, "stages")
        self.criteria = _index(document, "criteria")
        self.transitions = _index(document, "transitions")

        for type_id, item in self.types.items():
            _text(item.get("graph_id"), f"type {type_id} 的 graph_id")

        self._outgoing = {stage_id: [] for stage_id in self.stages}
        for stage_id, stage in self.stages.items():
            type_id = _text(stage.get("type_id"), f"阶段 {stage_id} 的 type_id")
            if type_id not in self.types:
                raise ValueError(f"阶段 {stage_id} 引用了未知 type：{type_id}")
            watch = stage.get("watch", [])
            if not isinstance(watch, list):
                raise ValueError(f"阶段 {stage_id} 的 watch 需要是判据编号列表")
            seen = set()
            for key in watch:
                _text(key, f"阶段 {stage_id} 的 watch")
                if key in seen:
                    raise ValueError(f"阶段 {stage_id} 重复监测判据 {key}")
                seen.add(key)
                criterion = self.criteria.get(key)
                if criterion is None:
                    raise ValueError(f"阶段 {stage_id} 的 watch 引用了未知判据 {key}")
                if (criterion.get("kind", "threshold") != "threshold"
                        or criterion.get("source") != "end_state"):
                    raise ValueError(f"阶段 {stage_id} 的 watch 需要轮末阈值判据：{key}")
            if "graph_id" in stage:
                raise ValueError(f"阶段 {stage_id} 的 graph_id 应放在所属 type {type_id} 上")

        for transition_id, transition in self.transitions.items():
            for field in ("from_stage", "to_stage"):
                stage_id = _text(transition.get(field), f"转移 {transition_id} 的 {field}")
                if stage_id not in self.stages:
                    raise ValueError(f"转移 {transition_id} 的 {field} 引用了未知阶段：{stage_id}")

            criteria = transition.get("all_of")
            if not isinstance(criteria, list) or not criteria:
                raise ValueError(f"转移 {transition_id} 的 all_of 需要列出至少一个判据")
            for criterion_id in criteria:
                _text(criterion_id, f"转移 {transition_id} 的判据编号")
                if criterion_id not in self.criteria:
                    raise ValueError(f"转移 {transition_id} 引用了未知判据：{criterion_id}")

            self._outgoing[transition["from_stage"]].append(transition_id)

    def graph_for_stage(self, stage_id):
        type_id = self.stages[stage_id]["type_id"]
        return self.types[type_id]["graph_id"]

    def outgoing(self, stage_id):
        """返回从该阶段出发的一步转移；保留判据和是否跨 type。"""
        source_type = self.stages[stage_id]["type_id"]
        routes = []
        for transition_id in self._outgoing[stage_id]:
            transition = self.transitions[transition_id]
            target = transition["to_stage"]
            target_type = self.stages[target]["type_id"]
            routes.append({
                "transition_id": transition_id,
                "from_stage": stage_id,
                "to_stage": target,
                "from_type": source_type,
                "to_type": target_type,
                "requires_type_change": source_type != target_type,
                "all_of": list(transition["all_of"]),
            })
        return routes


def load_lineage(path):
    path = Path(path)
    try:
        with path.open(encoding="utf-8-sig") as stream:
            return LineageDefinition(json.load(stream))
    except ValueError as error:
        raise ValueError(f"{path}: {error}") from error
