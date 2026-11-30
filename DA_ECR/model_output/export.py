"""组装并冻结一次运行采用的 graph、cell 和模型结果。"""

import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .assemble import assemble_model


def export_model(graph, cell, *, history_dir, run_dir):
    """将模型写到 run_dir/model，成功后返回该目录。"""
    run_dir = Path(run_dir)
    destination = run_dir / "model"
    if destination.exists():
        raise FileExistsError(f"本次运行已经有模型快照：{destination}")

    assembled = assemble_model(graph, cell, history_dir=history_dir)
    documents = {
        "graph.json": graph,
        "cell.json": cell,
        "assembled.json": assembled,
    }

    run_dir.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=run_dir, prefix=".export-") as temporary:
        staged = Path(temporary) / "model"
        staged.mkdir()
        for filename, document in documents.items():
            path = staged / filename
            with path.open("w", encoding="utf-8") as stream:
                json.dump(document, stream, ensure_ascii=False, indent=2, allow_nan=False)
                stream.write("\n")

        # 三份文件全部写好，再一次性发布整个目录。
        staged.rename(destination)

    return destination
