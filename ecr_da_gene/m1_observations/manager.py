import json
from pathlib import Path
from tempfile import NamedTemporaryFile

from shared.contracts import validate
from shared.io import read_json, read_rows
from .methods.time_axis import read_time
from .routing import resolve


def prepare(dataset_path, task_path):
    validate(dataset_path, task_path)
    dataset = read_json(dataset_path)
    tick = float(read_json(task_path)["tick_seconds"])
    records = []
    for table in dataset["tables"]:
        path = Path(dataset_path).parent / table["file"]
        for line, row in read_rows(path, table["identity_columns"].values()):
            identity = {k: row[c] for k, c in table["identity_columns"].items()}
            source = {"table": table["id"], "file": table["file"], "line": line}
            for index, out in enumerate(table["outputs"], 1):
                try:
                    reader, destinations = resolve(out)
                    time = read_time(out, row, tick)
                    result = reader(out, row, time)
                except ValueError as exc:
                    raise ValueError(f"{path}:{line}: {exc}") from exc
                record = dict(out)
                record.update(result)
                record.update(id=f"{dataset['dataset_id']}/{table['id']}/{line}/{index}",
                              identity=identity, source=source, method=table["method"],
                              objects={**table["objects"], **out.get("objects", {})},
                              background=table["background"], time=time, destinations=destinations)
                records.append(record)
    return {"schema_version": 1, "dataset_id": dataset["dataset_id"], "source": dataset["source"],
            "tick_seconds": tick, "observations": records}


def save_bundle(bundle, path):
    payload = json.dumps(bundle, ensure_ascii=False, indent=2, allow_nan=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    with NamedTemporaryFile("w", dir=path.parent, delete=False, encoding="utf-8") as stream:
        temp = Path(stream.name)
        try:
            stream.write(payload + "\n")
            stream.flush()
            temp.replace(path)
        finally:
            temp.unlink(missing_ok=True)
