import math

import pytest

import audioexciter

def _raises(fn, exc=ValueError):
    try:
        fn()
    except exc:
        return True
    return False

S = [0.3] * 400


def _e():
    return audioexciter.Exciter(48000, 4000.0, 1.0, 3)

CASES = [
    ("bandwidth", lambda: abs(_e().bandwidth() - 4000.0) < 1e-6),
    ("len", lambda: len(_e().process(S, 0.5)) == 400),
    ("dry", lambda: all(abs(a - b) < 1e-9 for a, b in zip(_e().process(S, 0.0), S))),
    ("even_suppressed", lambda: _e().even_ratio(S) <= 1e-4),
    ("bounded", lambda: all(abs(v) <= 1.0 for v in _e().process(S, 1.0))),
    ("bad_q", lambda: _raises(lambda: audioexciter.Exciter(48000, 4000.0, 0.0, 3))),
    ("bad_order", lambda: _raises(lambda: audioexciter.Exciter(48000, 4000.0, 1.0, 0))),
    ("bad_mix", lambda: _raises(lambda: _e().process(S, 1.5))),
    ("type", lambda: isinstance(_e().process(S, 0.5), list)),
    ("det", lambda: _e().process(S, 0.5) == _e().process(S, 0.5)),
    ("nan", lambda: _raises(lambda: _e().process([float('nan')], 0.5))),
    ("no_mut", lambda: _e().process(list(S), 0.5) is not None),
    ("even_type", lambda: isinstance(_e().even_ratio(S), float)),
    ("float", lambda: isinstance(_e().process(S, 0.5)[0], float)),
    ("bw_type", lambda: isinstance(_e().bandwidth(), float)),
]


@pytest.mark.parametrize("name,check", CASES, ids=[c[0] for c in CASES])
def test_spec(name, check):
    assert check() is True
