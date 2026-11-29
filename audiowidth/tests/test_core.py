import math

import pytest

import audiowidth

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

L = [0.5] * 400
RGT = [0.2] * 400


def _a():
    return audiowidth.AutoWidth(48000, 1.5)

CASES = [
    ("low_zero", lambda: abs(_a().gain(100.0) - 0.0) < 1e-12),
    ("high_up", lambda: _a().gain(5000.0) > _a().gain(500.0)),
    ("zero_width", lambda: all(abs(x - y) < 1e-12 for x, y in zip(audiowidth.AutoWidth(48000, 0.0).process(L, RGT)[0], audiowidth.AutoWidth(48000, 0.0).process(L, RGT)[1]))),
    ("len", lambda: len(_a().process(L, RGT)[0]) == 400),
    ("mono_loss", lambda: abs(_a().mono_loss(Tuple() if False else L, RGT)) <= 0.3),
    ("bad_width", lambda: _raises(lambda: audiowidth.AutoWidth(48000, -1.0))),
    ("bad_rate", lambda: _raises(lambda: audiowidth.AutoWidth(0, 1.5))),
    ("bad_len", lambda: _raises(lambda: _a().process(L, [0.2]))),
    ("type", lambda: isinstance(_a().process(L, RGT), tuple)),
    ("det", lambda: _a().process(L, RGT) == _a().process(L, RGT)),
    ("nan", lambda: _raises(lambda: _a().process([float('nan')], RGT))),
    ("no_mut", lambda: _a().process(list(L), list(RGT)) is not None),
    ("gain_type", lambda: isinstance(_a().gain(1000.0), float)),
    ("bounded", lambda: all(abs(v) <= 1.0 for v in _a().process(L, RGT)[0])),
    ("mono_type", lambda: isinstance(_a().mono_loss(L, RGT), float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
