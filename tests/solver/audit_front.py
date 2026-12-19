"""Fingerprint every assembled row before scaling, including its column map."""
import hashlib
import json
from pathlib import Path
import struct
import sys


def audit(root, regions, order):
    data = []
    whole = hashlib.sha256()
    entries = 0
    with (root / "OOC/original.bin").open("rb") as file:
        def take(n):
            b = file.read(n)
            if len(b) != n:
                raise ValueError("Truncated frontal matrix")
            whole.update(b)
            return b
        for r in range(1, regions + 1):
            rows, width = struct.unpack("<ii", take(8))
            if not (1 <= rows <= order and 1 <= width <= order):
                raise ValueError("Unexpected dimensions")
            col = take(4 * width)
            idx = struct.unpack(f"<{width}i", col)
            if not (1 <= idx[0] <= idx[-1] <= order and tuple(sorted(set(idx))) == idx):
                raise ValueError("Unsorted indices")
            entry = dict(region=r, rows=rows, width=width, columns=hashlib.sha256(col).hexdigest(), hashes=[])
            for _ in range(rows):
                values = take(width * 8)
                entry["hashes"].append(hashlib.sha256(values).hexdigest())
            entries += rows * width
            data.append(entry)
        if file.read(1) or sum(d["rows"] for d in data) != order:
            raise ValueError("Inconsistent matrix size")
    info = dict(sha256=whole.hexdigest(), order=order, packed_values=entries, regions=data)
    (root/"matrix.json").write_text(json.dumps(info, indent=1) + "\n")
    print("Original unscaled matrix with explicit column maps", order, entries, info["sha256"])


if __name__ == "__main__":
    audit(Path(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
