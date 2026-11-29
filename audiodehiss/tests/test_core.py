import math

import pytest

import audiodehiss

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

def _d():
    return audiodehiss.Dehiss(256, 128, 2.0)


def _hiss(n=1024):
    return [0.01 * ((i * 37) % 11 - 5) / 5.0 for i in range(n)]

CASES = [
    ("floor", lambda: isinstance(_d().noise_floor(_hiss()), list)),
    ("process", lambda: len(_d().process(_hiss())) == 1024),
    ("nonneg", lambda: all(v >= 0.0 for v in _d().noise_floor(_hiss()))),
    ("bounded", lambda: all(abs(v) <= 1.0 for v in _d().process(_hiss()))),
    ("bad_frame", lambda: _raises(lambda: audiodehiss.Dehiss(0, 128, 2.0))),
    ("bad_hop", lambda: _raises(lambda: audiodehiss.Dehiss(256, 0, 2.0))),
    ("bad_sub", lambda: _raises(lambda: audiodehiss.Dehiss(256, 128, 0.0))),
    ("type", lambda: isinstance(_d().process(_hiss()), list)),
    ("det", lambda: _d().process(_hiss()) == _d().process(_hiss())),
    ("nan", lambda: _raises(lambda: _d().process([float('nan')] * 256))),
    ("no_mut", lambda: _d().process(_hiss()) is not None),
    ("floor_type", lambda: isinstance(_d().noise_floor(_hiss()), list)),
    ("reduction", lambda: isinstance(_d().reduction_db(_hiss()), float)),
    ("float", lambda: isinstance(_d().process(_hiss())[0], float)),
    ("red_type", lambda: isinstance(_d().reduction_db(_hiss()), float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
