import hashlib
import json
import os
import re
from pathlib import Path
from tempfile import NamedTemporaryFile

from shared.contracts import require
from shared.io import read_json


def version(report):
    data = json.dumps(report, sort_keys=True, allow_nan=False).encode()
    return hashlib.sha256(data).hexdigest()


def record(report, folder):
    require(report["status"] in ("estimated", "unique", "combined_only"), "no estimable rule")
    key = version(report)
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / (key + ".json")
    with NamedTemporaryFile(dir=folder, mode="w", encoding="utf-8", delete=False) as stream:
        temp = Path(stream.name)
    try:
        temp.write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
        try:
            os.link(temp, path)
        except FileExistsError:
            load(folder, key)
    finally:
        temp.unlink(missing_ok=True)
    return key


def load(folder, key):
    require(re.fullmatch("[a-f0-9]{64}", key), "invalid history version")
    report = read_json(folder / (key + ".json"))
    require(version(report) == key, "history content differs from locked version")
    return report
