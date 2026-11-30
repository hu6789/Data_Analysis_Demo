"""按原始测量性质整理一个 gene 的历史证据，供局部参数选材。"""

from history_update.update import list_evidence_ids, read_evidence


def gene_evidence_inventory(gene_id, *, history_dir):
    """返回观测分组、机制关系和其他记录的引用。仅查询指定 gene 的索引。"""
    groups = {}
    relations = []
    other = []

    ids = list_evidence_ids(
        object_kind="gene", object_id=gene_id, history_dir=history_dir
    )
    for evidence_id in sorted(set(ids)):
        record = read_evidence(evidence_id, history_dir=history_dir)
        fields = record.get("fields", {})
        kind = record.get("kind")
        if kind == "relation":
            relations.append({"evidence_id": evidence_id, "fields": fields})
            continue
        if kind != "observation":
            other.append({"evidence_id": evidence_id, "kind": kind})
            continue

        # 这四项相同只表示放在同一个目录项里。
        # 位点、扰动、重复、采样时刻等仍在各条记录里，后续选材时逐项核对。
        key = tuple(fields.get(name) for name in (
            "quantity", "unit", "scale_id", "context_id"
        ))
        if key not in groups:
            groups[key] = {
                "quantity": key[0], "unit": key[1],
                "scale_id": key[2], "context_id": key[3], "records": [],
            }

        groups[key]["records"].append({
            "evidence_id": evidence_id,
            "fields": fields,
            "raw_value": record.get("raw_value"),
            "value": record.get("value"),
            "source_file": record.get("source_file"),
            "source_line": record.get("source_line"),
        })

    return {
        "gene_id": gene_id,
        "observation_groups": list(groups.values()),
        "relations": relations,
        "other": other,
    }
