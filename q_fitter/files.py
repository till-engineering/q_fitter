"""Small helpers to read the files of Pore_Detection and the labeler (shared by data.py and geometry.py)."""

import json
import math
from pathlib import Path

import cv2
import numpy as np


def read_rows(path: Path) -> list[dict]:
    """Column-wise JSON table ({"column": [values]}) -> list of rows."""
    with open(path, encoding="utf-8") as file:
        table = json.load(file)
    return [dict(zip(table, values)) for values in zip(*table.values())]


def read_image(path: Path, flags: int) -> np.ndarray:
    """cv2.imread that also works with non-ASCII paths."""
    image = cv2.imdecode(np.fromfile(path, dtype=np.uint8), flags)
    if image is None:
        raise OSError(f"cannot read {path}")
    return image


def is_empty(value) -> bool:
    return value is None or (isinstance(value, float) and math.isnan(value))
