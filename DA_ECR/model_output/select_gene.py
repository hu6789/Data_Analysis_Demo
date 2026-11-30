"""按当前任务，从 gene 历史中选取适用的候选结果。"""

from history_update.update import list_evidence_ids, read_evidence


def select_gene_candidates(gene, tfs, *, purpose, context_id, comparison_id,
                           quantity, scale_id, unit, history_dir):
    """选择固定双扰动条件下的读数预测，保留所有匹配候选。"""
    if purpose != "perturbation_readout":
        return {
            "status": "unsupported_purpose",
            "reason": f"当前选择器支持固定扰动读数，尚未接入用途 {purpose!r}",
            "candidates": [],
        }

    if not isinstance(tfs, (list, tuple)) or len(tfs) != 2:
        raise ValueError("固定双扰动任务需要两个 TF")
    if not all(isinstance(tf, str) and tf.strip() for tf in tfs):
        raise ValueError("TF 名称不能为空")
    expected_tfs = sorted(tf.strip() for tf in tfs)
    if expected_tfs[0] == expected_tfs[1]:
        raise ValueError("双扰动任务需要两个不同的 TF")

    required = {
        "object_id": gene,
        "context_id": context_id,
        "comparison_id": comparison_id,
        "quantity": quantity,
        "scale_id": scale_id,
        "unit": unit,
    }
    if not all(isinstance(value, str) and value.strip() for value in required.values()):
        raise ValueError("请明确 gene、实验背景、比较条件、读数和标尺")

    candidates = []
    ids = list_evidence_ids(object_kind="gene", object_id=gene, history_dir=history_dir)
    for evidence_id in ids:
        record = read_evidence(evidence_id, history_dir=history_dir)
        if record["kind"] != "candidate_prediction":
            continue

        fields = record["fields"]
        if any(fields.get(name) != value for name, value in required.items()):
            continue
        # gene-pair 写入历史时已经按名称排序。
        if [fields.get("tf_a"), fields.get("tf_b")] != expected_tfs:
            continue

        candidates.append({
            "evidence_id": evidence_id,
            "value": record["value"],
            "formula": record["formula"],
            "assumption": record["assumption"],
            "sources": record["sources"],
        })

    return {
        "status": "matched" if candidates else "no_match",
        "reason": "已按用途、TF 组合和实验条件匹配"
                  if candidates else "历史中尚无符合这些条件的双扰动读数预测",
        "candidates": candidates,
    }
