import math

import pytest

import audiopresence

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

S = [0.2] * 400


def _p():
    return audiopresence.Presence(48000, 4.0, 3000.0)

CASES = [
    ("gain", lambda: abs(_p().response(8000.0) - 1.585) < 0.1),
    ("mid_flat", lambda: abs(_p().response(500.0) - 1.0) < 0.05),
    ("len", lambda: len(_p().process(S)) == 400),
    ("dc", lambda: abs(sum(_p().process(S)) / 400) < 0.05),
    ("bad_gain", lambda: _raises(lambda: audiopresence.Presence(48000, 0.0, 3000.0))),
    ("bad_freq", lambda: _raises(lambda: audiopresence.Presence(48000, 4.0, 0.0))),
    ("bad_rate", lambda: _raises(lambda: audiopresence.Presence(0, 4.0, 3000.0))),
    ("type", lambda: isinstance(_p().process(S), list)),
    ("det", lambda: _p().process(S) == _p().process(S)),
    ("nan", lambda: _raises(lambda: _p().process([float('nan')]))),
    ("no_mut", lambda: _p().process(list(S)) is not None),
    ("resp_type", lambda: isinstance(_p().response(1000.0), float)),
    ("bounded", lambda: all(abs(v) <= 2.0 for v in _p().process(S))),
    ("float", lambda: isinstance(_p().process(S)[0], float)),
    ("harmonics", lambda: isinstance(_p().harmonics(S), list)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
