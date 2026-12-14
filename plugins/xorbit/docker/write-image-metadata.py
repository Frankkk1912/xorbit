#!/usr/bin/env python3
"""Write /opt/xorbit/image.json: what this runtime image is and what it locks."""
import hashlib
import json
import os
import pathlib

root = pathlib.Path("/opt/xorbit")


def reference(relative: str) -> dict:
    path = root / relative
    return {"path": str(path), "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}


metadata = {
    "schema_version": "1.0",
    "artifact_type": "xorbit_runtime_image",
    "name": f"xorbit-{os.environ['XORBIT_VARIANT']}",
    "version": os.environ["XORBIT_VERSION"],
    "revision": os.environ["XORBIT_REVISION"],
    "created": os.environ["XORBIT_CREATED"],
    "conda_lock": reference("conda-explicit.lock"),
    "python_lock": reference("plugin/uv.lock"),
}
gnina_lock = root / "gnina" / "cuda-explicit.lock"
if gnina_lock.is_file():
    metadata["gnina"] = {
        "version": os.environ["GNINA_VERSION"],
        "binary_sha256": os.environ["GNINA_SHA256"],
        "cuda_lock": reference("gnina/cuda-explicit.lock"),
    }
(root / "image.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
