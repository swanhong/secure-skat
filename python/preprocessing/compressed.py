"""Prepared format 9: concatenated gzip members, each holding up to 4096 rows."""
import gzip
import json
from pathlib import Path

import numpy as np

CHUNK_ROWS = 4096  # A multiple of eight keeps packed call masks byte-aligned.


def write_block(path: Path, matrix: np.ndarray, *, calls: bool = False, compression: str = "gzip") -> list[int]:
    rows, columns = matrix.shape
    starts = range(0, rows, CHUNK_ROWS) if rows and columns else (0,)
    offsets = [0]
    with path.open("wb") as output:
        for start in starts:
            chunk = matrix[start:start + CHUNK_ROWS]
            values = (np.packbits((chunk >= 0).reshape(-1), bitorder="little")
                      if calls else np.asarray(chunk, dtype=np.int8).clip(0))
            if compression == "gzip":
                with gzip.GzipFile(filename="", fileobj=output, mode="wb", compresslevel=1, mtime=0) as member:
                    member.write(values.tobytes())
            else:
                output.write(values.tobytes())
            offsets.append(output.tell())
    return offsets


def write_index(directory: Path, entries: dict[str, list[int]]) -> None:
    (directory / "chunks.json").write_text(json.dumps(entries, separators=(",", ":")) + "\n")
