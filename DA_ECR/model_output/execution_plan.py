"""将 graph 的 Node 分批声明整理成可冻结、可回放的执行步骤表。"""

import ast


def build_node_plan(graph, assembled):
    """生成 Node 阶段执行计划。只读 graph 和已有组装结果。"""
    if graph["graph_id"] != assembled["graph_id"]:
        raise ValueError("graph 与组装结果的 graph_id 不一致")

    definitions = {item["id"]: item for item in graph.get("reactions", [])}
    bindings = {item["reaction_id"]: item for item in assembled["reaction_section"]}
    if definitions.keys() != bindings.keys():
        raise ValueError("graph 与组装结果的反应清单不一致")

    batches = graph.get("node_batches")
    if batches is None:
        if len(definitions) > 1:
            raise ValueError("多反应 graph 需要声明 node_batches，以确定读取和提交顺序")
        batches = [list(definitions)] if definitions else []

    if not isinstance(batches, list):
        raise ValueError("node_batches 需要是分批列表")

    seen = set()
    plan = []
    for batch_number, members in enumerate(batches, start=1):
        if not isinstance(members, list) or not members:
            raise ValueError(f"Node 第 {batch_number} 批需要非空的反应 ID 列表")

        steps = []
        for reaction_id in members:
            if reaction_id not in definitions:
                raise ValueError(f"node_batches 引用了未知反应：{reaction_id}")
            if reaction_id in seen:
                raise ValueError(f"同一反应在 Node 阶段出现多次：{reaction_id}")
            seen.add(reaction_id)

            definition = definitions[reaction_id]
            reaction = bindings[reaction_id]
            state_bindings = definition["state_bindings"]
            expression = ast.parse(reaction["rate_expression"], mode="eval")
            symbols = {node.id for node in ast.walk(expression) if isinstance(node, ast.Name)}
            state_inputs = symbols.intersection(state_bindings)

            previous = definition.get("previous_tick_inputs", [])
            if not isinstance(previous, list) or not all(isinstance(s, str) for s in previous):
                raise ValueError(f"{reaction_id}: previous_tick_inputs 需要是符号名列表")
            invalid = set(previous) - state_inputs
            if invalid:
                raise ValueError(f"{reaction_id}: 上轮读取标记不是公式的状态输入：{sorted(invalid)}")

            reads = {}
            for symbol in sorted(state_inputs):
                reads[symbol] = {
                    "state_id": state_bindings[symbol]["state_id"],
                    "read_from": "previous_tick" if symbol in previous else "batch_start",
                }

            writes = []
            for symbol, coefficient in reaction["stoichiometry"].items():
                if symbol in state_bindings:
                    writes.append({
                        "symbol": symbol,
                        "state_id": state_bindings[symbol]["state_id"],
                        "coefficient": coefficient,
                    })

            steps.append({
                "step_id": f"node/{reaction_id}",
                "reaction_id": reaction_id,
                "formula_evidence_id": reaction["formula_evidence_id"],
                "output_kind": "rate",
                "output_unit": reaction["rate_unit"],
                "reads": reads,
                "writes": writes,
                "binding_status": reaction["status"],
                "gaps": list(reaction["gaps"]),
            })

        plan.append({
            "batch": batch_number,
            "commit": "after_batch",
            "steps": steps,
        })

    omitted = definitions.keys() - seen
    if omitted:
        raise ValueError(f"node_batches 遗漏了反应：{sorted(omitted)}")

    return {"graph_id": graph["graph_id"], "stage": "node", "batches": plan}
