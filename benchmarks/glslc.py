#!/usr/bin/env python3
"""Stands in for glslc: gives the stored result for a shader, so that every machine runs the same one.

Two versions of glslc can make different code from the same source. What is not in the folder `shaders` is compiled
by the real glslc, $FMMGEN_REAL_GLSLC, and added to it. A name there is the hash of the source and the options.
"""
import hashlib
import os
import subprocess
import sys
from pathlib import Path

STORE = Path(__file__).resolve().parent / "shaders"


def main(arguments):
    source = next(a for a in arguments if a.endswith(".comp"))
    output = arguments[arguments.index("-o") + 1]
    options = [a for a in arguments if a not in (source, output, "-o", "-mfmt=c")]
    key = hashlib.sha256(repr(sorted(options)).encode() + Path(source).read_bytes()).hexdigest()[:24]
    stored = STORE / f"{key}.spv"
    if not stored.exists():
        STORE.mkdir(exist_ok=True)
        part = stored.with_suffix(f".{os.getpid()}")
        real = os.environ.get("FMMGEN_REAL_GLSLC") or "glslc"
        try:
            done = subprocess.run([real, *options, source, "-o", str(part)]).returncode
        except OSError:
            sys.exit(f"{source} has no stored shader in {STORE}, and there is no glslc to compile it with")
        if done:
            return done
        os.replace(part, stored)
    data = stored.read_bytes()
    if "-mfmt=c" in arguments:
        words = (int.from_bytes(data[i:i + 4], "little") for i in range(0, len(data), 4))
        Path(output).write_text("{" + ",\n".join(f"0x{w:08x}" for w in words) + "}\n")
    else:
        Path(output).write_bytes(data)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
