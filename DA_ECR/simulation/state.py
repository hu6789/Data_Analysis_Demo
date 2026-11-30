"""保存跨 tick 状态，并按批提交已经结算的状态变化量。"""

from contextlib import contextmanager
from math import fsum, isfinite


def _number(value, label):
    if type(value) not in (int, float):
        raise ValueError(f"{label}: 需要有限数值，收到 {value!r}")
    try:
        number = float(value)
    except OverflowError as error:
        raise ValueError(f"{label}: 数值超出范围") from error
    if not isfinite(number):
        raise ValueError(f"{label}: 需要有限数值，收到 {value!r}")
    return number


class SimulationState:
    def __init__(self, initial_values):
        self._current = {
            name: _number(value, name) for name, value in initial_values.items()
        }
        self._previous_tick = None
        self._pending = None
        self.tick = 0

    def install_handoff(self, active):
        """在两个 tick 之间接收已核对的活动状态，延续当前轮号。"""
        if self._previous_tick is not None or self._pending is not None:
            raise ValueError("只能在两个 tick 之间交接分子状态")
        values = {name: _number(value, name) for name, value in active.items()}
        self._current = values

    def begin_tick(self):
        if self._previous_tick is not None:
            raise ValueError("上一轮尚未结束")
        self._previous_tick = self._current.copy()
        self.tick += 1

    def begin_batch(self):
        if self._previous_tick is None:
            raise ValueError("请先开始一个 tick")
        if self._pending is not None:
            raise ValueError("上一批尚未提交")
        self._pending = {}

    def read(self, state_id, *, read_from="batch_start"):
        if self._pending is None:
            raise ValueError("请先开始一个 batch")
        if read_from == "batch_start":
            values = self._current
        elif read_from == "previous_tick":
            values = self._previous_tick
        else:
            raise ValueError(f"未知读取方式：{read_from!r}")
        if state_id not in values:
            raise ValueError(f"找不到状态：{state_id}")
        return values[state_id]

    def add_delta(self, state_id, delta):
        if self._pending is None:
            raise ValueError("请先开始一个 batch")
        if state_id not in self._current:
            raise ValueError(f"找不到需要更新的状态：{state_id}")
        change = _number(delta, state_id)
        self._pending.setdefault(state_id, []).append(change)

    def commit_batch(self):
        if self._pending is None:
            raise ValueError("没有可提交的 batch")

        # 先算完整批次；任一状态计算失败时，其他状态也不会被提前写入。
        changes = {}
        for state_id, contributions in self._pending.items():
            old = self._current[state_id]
            delta = fsum(contributions)
            new = _number(old + delta, state_id)
            changes[state_id] = {"old": old, "delta": delta, "new": new}

        self._current.update({name: item["new"] for name, item in changes.items()})
        self._pending = None
        return changes

    @contextmanager
    def batch(self):
        """正常退出时提交整批；出错时丢弃本批暂存，保留此前已提交状态。"""
        self.begin_batch()
        changes = {}
        try:
            yield changes
            changes.update(self.commit_batch())
        finally:
            self._pending = None

    def end_tick(self):
        if self._previous_tick is None:
            raise ValueError("没有正在运行的 tick")
        if self._pending is not None:
            raise ValueError("本轮还有尚未提交的 batch")
        self._previous_tick = None
        return self._current.copy()
