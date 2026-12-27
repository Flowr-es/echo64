# SPDX-License-Identifier: GPL-2.0-only
"""Offline framing and mute checks without a capture device."""
import struct
import subprocess

tool = "./build/crown_pipe"
# Four distinct channels and a silent speaker reference. Preserve sign, scale
# and channel order. A truncated block must never generate an extra reply.
block = struct.pack("<10h", -32768, 0, 0, 0, 0, 0, 400, 800, 1200, 0) * 160
expected = struct.pack("<2h", -8192, 600) * 160
for args in ([], ["--steer"]):
    for data, code, output in (
        (b"", 0, b""),
        (block, 0, expected),
        (block + b"x", 2, expected),
        (block + bytes(3200), 0, expected + bytes(640)),
        (block[:-1], 2, b""),
    ):
        p = subprocess.run([tool, *args], input=data, capture_output=True, timeout=10)
        assert p.returncode == code and p.stdout == output, (p.returncode, p.stderr)
print("PASS crown_pipe")
