import math

import pytest

import audioknee

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

S = [0.5] * 400


def _k():
    return audioknee.Knee(-20.0, 4.0, 6.0)

CASES = [
    ("below", lambda: abs(_k().curve(-40.0)) < 1e-9),
    ("above", lambda: abs(_k().curve(-5.0) - (_k().curve(-10.0) - 0.75 * 5.0)) < 1e-6),
    ("knee_mid", lambda: isinstance(_k().curve(-20.0), float)),
    ("hard", lambda: abs(audioknee.Knee(-20.0, 4.0, 0.0).curve(-15.0) - (-0.75 * 5.0)) < 1e-9),
    ("len", lambda: len(_k().process(S)) == 400),
    ("bounded", lambda: all(abs(v) <= 1.0 for v in _k().process([2.0] * 500))),
    ("bad_ratio", lambda: _raises(lambda: audioknee.Knee(-20.0, 1.0, 6.0))),
    ("bad_knee", lambda: _raises(lambda: audioknee.Knee(-20.0, 4.0, -1.0))),
    ("bad_threshold", lambda: _raises(lambda: audioknee.Knee(0.0, 4.0, 6.0))),
    ("type", lambda: isinstance(_k().curve(-15.0), float)),
    ("det", lambda: _k().process(S) == _k().process(S)),
    ("nan", lambda: _raises(lambda: _k().process([float('nan')]))),
    ("no_mut", lambda: _k().process(list(S)) is not None),
    ("slope", lambda: isinstance(_k().slope(-5.0), float)),
    ("float", lambda: isinstance(_k().process(S)[0], float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
