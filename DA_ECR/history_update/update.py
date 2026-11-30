"""登记和读取有稳定编号的历史证据。"""

import hashlib
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile


def save_evidence(record, *, history_dir):
    """保存一份记录，返回 (记录编号, 本次是否新建)。"""
    # 排序后，同样的字段和值会生成同一份字节内容。
    text = json.dumps(
        record,
        ensure_ascii=False,
        sort_keys=True,
        indent=2,
        allow_nan=False,
    ) + "\n"
    content = text.encode("utf-8")
    evidence_id = hashlib.sha256(content).hexdigest()

    directory = Path(history_dir) / "evidence"
    directory.mkdir(parents=True, exist_ok=True)
    destination = directory / f"{evidence_id}.json"

    # 先写完整的临时文件，再一次性让正式文件名可见。
    with NamedTemporaryFile(dir=directory, delete=False) as stream:
        temporary = Path(stream.name)

    try:
        temporary.write_bytes(content)
        try:
            os.link(temporary, destination)
        except FileExistsError:
            if destination.read_bytes() != content:
                raise ValueError(f"历史文件内容与编号不符：{destination}")
            return evidence_id, False
        return evidence_id, True
    finally:
        temporary.unlink(missing_ok=True)


def read_evidence(evidence_id, *, history_dir):
    """按编号读取记录，并检查文件内容是否仍与编号一致。"""
    if len(evidence_id) != 64 or any(c not in "0123456789abcdef" for c in evidence_id):
        raise ValueError(f"无效的证据编号：{evidence_id!r}")

    path = Path(history_dir) / "evidence" / f"{evidence_id}.json"
    content = path.read_bytes()
    if hashlib.sha256(content).hexdigest() != evidence_id:
        raise ValueError(f"历史文件内容与编号不符：{path}")
    return json.loads(content)


def _object_directory(history_dir, object_kind, object_id):
    """定位一个对象的索引目录，避免对象名被解释成多层路径。"""
    from urllib.parse import quote

    if object_kind not in ("node", "passive", "gene", "behavior", "edge"):
        raise ValueError(f"未知的对象类别：{object_kind!r}")
    if not isinstance(object_id, str) or not object_id.strip():
        raise ValueError("对象标识不能为空")
    if object_id in (".", ".."):
        raise ValueError(f"无效的对象标识：{object_id!r}")

    name = quote(object_id, safe="")
    return Path(history_dir) / "objects" / object_kind / name


def link_evidence(evidence_id, *, object_kind, object_id, history_dir):
    """将已有证据关联到一个对象。重复关联得到同一个引用。"""
    directory = _object_directory(history_dir, object_kind, object_id)
    read_evidence(evidence_id, history_dir=history_dir)
    directory.mkdir(parents=True, exist_ok=True)
    reference = directory / f"{evidence_id}.ref"
    try:
        reference.touch(exist_ok=False)
    except FileExistsError:
        return False
    return True


def list_evidence_ids(*, object_kind, object_id, history_dir):
    """列出某个对象引用的证据编号；没有记录时返回空列表。"""
    directory = _object_directory(history_dir, object_kind, object_id)
    return sorted(path.stem for path in directory.glob("*.ref"))
