"""按材料类型选择处理器，逐行返回处理结果。"""

from .dynamic_gene_formulas import build_dynamic_gene_record
from .observations import make_observation
from .reaction_formulas import make_reaction_formula
from .readers.tables import read_table
from .relations import make_relation


def make_dynamic_gene_formula(row, *, columns, metadata=None):
    """按表格说明提取字段，再交给动态 Gene 公式处理器。"""
    location = f"{row['source_file']}:{row['source_line']}"
    fields = dict(metadata or {})
    for field, column in columns.items():
        if field in fields:
            raise ValueError(f"{location}: 字段 {field!r} 同时来自列和共用说明")
        if column not in row["values"]:
            raise ValueError(f"{location}: 原表缺少列 {column!r}")
        fields[field] = row["values"][column]

    return build_dynamic_gene_record(
        fields, source_file=row["source_file"], source_line=row["source_line"]
    )


PROCESSORS = {
    "observation": make_observation,
    "relation": make_relation,
    "reaction_formula": make_reaction_formula,
    "dynamic_gene_formula": make_dynamic_gene_formula,
}


def process_table(path, *, kind, columns, metadata=None):
    """按指定类型处理一张同类记录表，并保留每行的来源。"""
    if kind not in PROCESSORS:
        choices = ", ".join(PROCESSORS)
        raise ValueError(f"{path}: 未知材料类型 {kind!r}，可选类型为 {choices}")

    processor = PROCESSORS[kind]
    for row in read_table(path):
        yield processor(row, columns=columns, metadata=metadata)
