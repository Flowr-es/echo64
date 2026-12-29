# SPDX-License-Identifier: GPL-2.0-only
"""Exercise the guarded playback worker using generated PCM only."""
from random import Random
from struct import Struct
from subprocess import run

N = 320
frame = Struct("<5h")
reply = Struct("<B320h")
rng = Random(87)


def worker(requests, code=0):
    p = run(["./build/crown_worker"], input=requests, capture_output=True, timeout=30)
    assert p.returncode == code and p.stdout[:4] == b"AEC4", (p.returncode, p.stderr)
    return list(reply.iter_unpack(p.stdout[4:]))


def power(values):
    return sum(v * v for v in values)


def direct(scale, hold=False, level=400):
    ref = [rng.randint(-level, level) for _ in range(N)]
    mic = [scale * v for v in ref]
    packet = bytes([hold]) + b"".join(frame.pack(x, x, x, x, r) for x, r in zip(mic, ref))
    return packet, mic


# Reject partial frames and unknown control bits. Never recycle an old reply.
valid = bytes(1 + N * frame.size)
assert worker(b"") == []
assert worker(b"\x02" + valid[1:], 2) == []
assert worker(valid + valid[:-1], 2) == [(0,) * (N + 1)]

# Freeze from cold, learn a direct path, then reverse polarity. While frozen,
# pass the unprocessed mix without discarding the learned path. Three
# consecutive, nontrivial growth events while adapting must restart learning.
cases = [(1, True)] * 8 + [(1, False)] * 100 + [(-1, True)] * 4
cases += [(1, True)] + [(-1, False)] * 3 + [(-1, True)]
requests, mixes = zip(*(direct(*case) for case in cases))
results = worker(b"".join(requests))
assert len(results) == len(cases)
for i in [*range(8), *range(108, 112), 113, 114, 115, 116]:
    assert list(results[i][1:]) == mixes[i], i
assert [r[0] for r in results[108:]] == [1, 1, 1, 1, 0, 1, 1, 2, 0]
assert power(results[112][1:]) * 50 < power(mixes[112])

# Quiet growth must still bypass, but must not cause a relearn.
loud = [direct(1, level=8000) for _ in range(160)]
quiet = [direct(-1, level=7) for _ in range(6)]
probe, mix = direct(1, hold=True, level=8000)
results = worker(b"".join(p for p, _ in loud + quiet) + probe)
assert [r[0] for r in results[-7:-1]] == [1] * 6
assert power(results[-1][1:]) * 1000 < power(mix)

# Strong coupling at a quiet playback level with a second, delayed path.
# Freeze learning during the independent near-end burst.
requests = bytearray()
history = [0] * 2048
before = 0
speech = []
for b in range(250):
    requests.append(int(b >= 200))
    for i in range(N):
        n = b * N + i
        ref = history[n % len(history)] = rng.randint(-31, 31)
        near = rng.randint(-200, 200) if b >= 200 else 0
        mics = [near + 2 * history[(n - 361 - m) % len(history)] +
                history[(n - 1234 - m) % len(history)] // 3 for m in range(4)]
        requests.extend(frame.pack(*mics, ref))
        if 150 <= b < 200:
            before += (sum(mics) / 4) ** 2
        if b >= 200:
            speech.append(near)
results = worker(requests)
assert len(results) == 250
after = sum(power(r[1:]) for r in results[150:200])
output = [v for r in results[200:] for v in r[1:]]
signal = power(speech)
error = power(v - s for v, s in zip(output, speech))
assert after * 30 < before and error * 20 < signal, (before, after, signal, error)
print("PASS crown_worker")
