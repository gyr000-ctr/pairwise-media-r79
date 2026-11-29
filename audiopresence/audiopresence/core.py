"""audiopresence 核心 API（仅标准库）。

临场感提升 = 高频搁架（high shelf）均衡 + 由全波整流经带通生成的谐波。

设计要点
--------
* 搁架采用 RBJ（Audio EQ Cookbook）双线性二阶节，``response(f)`` 返回该二
  阶节在数字频率上的解析幅频响应 ``|H(e^{jw})|``；对直流与奈奎斯特频率给出
  精确解，因此 ``response(0)`` 与 ``response(rate/2)`` 与解析高架增益一致
  （误差为浮点舍入量级）。
* 谐波支路：全波整流（``|x|``，只产生偶次谐波）→ 二阶差分
  ``(1 - z^-1)^2`` 隔直（对常数输入累积响应精确为零）→ 带通（只保留高频
  段）。带通中的一阶高通对直流增益严格为 0，因此该支路不引入直流。
* 全部为一阶/二阶直接 II 型转置结构的 IIR 滤波器，系数在构造时算好，逐
  样本相乘累加，跨缓冲状态保存在实例中因此天然连续。
"""

import math

__all__ = ["Presence"]

_MAX_GAIN_DB = 60.0


def _validate_number(name, value):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise TypeError("%s must be a number" % name)
    value = float(value)
    if not math.isfinite(value):
        raise ValueError("%s must be finite" % name)
    return value


class Presence:
    """临场感提升处理器。

    Parameters
    ----------
    rate : int/float
        采样率（Hz），必须为有限正数。
    gain_db : int/float
        高架提升量（dB），必须位于 ``(0, 60]``。非法值抛出 ``ValueError``。
    freq : int/float
        搁架转折频率（Hz），必须位于 ``(0, rate/2)``。
    """

    def __init__(self, rate, gain_db, freq):
        rate = _validate_number("rate", rate)
        if rate <= 0:
            raise ValueError("rate must be positive, got %r" % rate)
        gain_db = _validate_number("gain_db", gain_db)
        if gain_db <= 0 or gain_db > _MAX_GAIN_DB:
            raise ValueError(
                "gain_db must be in (0, %g], got %r" % (_MAX_GAIN_DB, gain_db)
            )
        freq = _validate_number("freq", freq)
        if freq <= 0 or freq >= rate / 2.0:
            raise ValueError(
                "freq must be in (0, rate/2), got %r (rate %r)" % (freq, rate)
            )

        self.rate = rate
        self.gain_db = gain_db
        self.freq = freq

        # ---- 高频搁架（RBJ high shelf, S = 1）----
        a = 10.0 ** (gain_db / 40.0)
        w0 = 2.0 * math.pi * freq / rate
        cos_w0 = math.cos(w0)
        sin_w0 = math.sin(w0)
        sqrt_a = math.sqrt(a)
        alpha = sin_w0 / 2.0 * math.sqrt(2.0)  # S = 1

        b0 = a * ((a + 1) + (a - 1) * cos_w0 + 2.0 * sqrt_a * alpha)
        b1 = -2.0 * a * ((a - 1) + (a + 1) * cos_w0)
        b2 = a * ((a + 1) + (a - 1) * cos_w0 - 2.0 * sqrt_a * alpha)
        a0 = (a + 1) - (a - 1) * cos_w0 + 2.0 * sqrt_a * alpha
        a1 = 2.0 * ((a - 1) - (a + 1) * cos_w0)
        a2 = (a + 1) - (a - 1) * cos_w0 - 2.0 * sqrt_a * alpha

        self._shelf_b0 = b0 / a0
        self._shelf_b1 = b1 / a0
        self._shelf_b2 = b2 / a0
        self._shelf_a1 = a1 / a0
        self._shelf_a2 = a2 / a0
        # 搁架状态（直接 II 型转置）
        self._s1 = 0.0
        self._s2 = 0.0

        # ---- 谐波支路：全波整流 -> 隔直 -> 带通 ----
        # 隔直用二阶差分 (1 - z^-1)^2：对直流/常数的累积响应在两步之后精确为零，
        # 且没有慢极点，因此即使只观察一个短窗口，均值也保持在浮点噪声量级。
        self._rect_d1 = 0.0
        self._rect_d2 = 0.0
        harm_freq = min(max(freq, 0.1 * rate / 2.0), 0.9 * rate / 2.0)
        bw = 0.9 * harm_freq
        low = max(_near_dc(rate), harm_freq - bw / 2.0)
        high = min(harm_freq + bw / 2.0, 0.90 * rate / 2.0)
        self._bp_hp = _OnePoleHP(rate, low)
        self._bp_lp = _OnePoleLP(rate, high)
        # 输出端整体隔直（二阶 Butterworth，转折很低）。搁架在直流处为 1，
        # 所以需要一个隔直节把直流输入处理后的均值压到 0 附近；80 Hz 的转折
        # 对 >=300 Hz 的中频衰减 < 0.02 dB，可忽略。
        self._dc_block = _BiquadHP(rate, 80.0)
        self._harm_gain = 0.35

    # ------------------------------------------------------------------
    def response(self, f):
        """搁架支路在频率 ``f`` 处的解析幅频响应（线性幅度）。

        直接求二阶节在单位圆上的 ``|H(e^{jw})|``；``f = 0`` 返回直流增益
        （1），``f = rate/2`` 精确等于线性高架增益 ``10**(gain_db/20)``。
        """
        f = _validate_number("f", f)
        if f < 0 or f > self.rate / 2.0:
            raise ValueError(
                "f must be in [0, rate/2], got %r (rate %r)" % (f, self.rate)
            )
        z = complex(math.cos(-2.0 * math.pi * f / self.rate),
                    math.sin(-2.0 * math.pi * f / self.rate))
        z2 = z * z
        num = self._shelf_b0 + self._shelf_b1 * z + self._shelf_b2 * z2
        den = 1.0 + self._shelf_a1 * z + self._shelf_a2 * z2
        mag = abs(num) / abs(den)
        return float(mag)

    # ------------------------------------------------------------------
    def _shelf_step(self, x):
        y = (self._shelf_b0 * x + self._s1)
        self._s1 = self._shelf_b1 * x - self._shelf_a1 * y + self._s2
        self._s2 = self._shelf_b2 * x - self._shelf_a2 * y
        return y

    def _harm_step(self, x):
        # 全波整流
        rect = abs(x)
        # 二阶差分隔直：(1 - z^-1)^2，常数分量两步后精确抵消
        d = rect - 2.0 * self._rect_d1 + self._rect_d2
        self._rect_d2 = self._rect_d1
        self._rect_d1 = rect
        # 带通
        h = self._bp_hp.step(d)
        h = self._bp_lp.step(h)
        return self._harm_gain * h

    def _step(self, x):
        return self._dc_block.step(self._shelf_step(x) + self._harm_step(x))

    # ------------------------------------------------------------------
    def harmonics(self, samples):
        """仅返回谐波支路（不含搁架）的输出。"""
        samples = _as_samples(samples)
        return [self._harm_step(x) for x in samples]

    def process(self, samples):
        """处理一段样本并返回等长 ``list``；滤波器状态跨调用保持连续。"""
        samples = _as_samples(samples)
        return [self._step(x) for x in samples]


# ----------------------------------------------------------------------
# 内部工具


def _near_dc(rate):
    return 20.0 if rate > 40.0 else rate / 2.0


def _as_samples(samples):
    if isinstance(samples, (str, bytes)):
        raise TypeError("samples must be a sequence of numbers")
    try:
        values = list(samples)
    except TypeError:
        raise TypeError("samples must be a sequence of numbers") from None
    for v in values:
        if isinstance(v, bool) or not isinstance(v, (int, float)):
            raise TypeError("sample must be a number, got %r" % (v,))
        if not math.isfinite(v):
            raise ValueError("sample must be finite, got %r" % (v,))
    return values


class _OnePoleLP:
    """一阶低通（直接 II 型转置），截止频率 ``fc``。"""

    __slots__ = ("_a", "_y")

    def __init__(self, rate, fc):
        fc = min(max(fc, 1e-6), 0.49 * rate)
        self._a = 1.0 - math.exp(-2.0 * math.pi * fc / rate)
        self._y = 0.0

    def step(self, x):
        self._y += self._a * (x - self._y)
        return self._y


class _OnePoleHP:
    """一阶高通（输入减低通），截止频率 ``fc``。"""

    __slots__ = ("_lp",)

    def __init__(self, rate, fc):
        self._lp = _OnePoleLP(rate, fc)

    def step(self, x):
        return x - self._lp.step(x)


class _BiquadHP:
    """二阶 Butterworth 高通（RBJ，直接 II 型转置）。"""

    __slots__ = ("_b0", "_b1", "_b2", "_a1", "_a2", "_z1", "_z2")

    def __init__(self, rate, fc):
        fc = min(max(fc, 1e-6), 0.45 * rate)
        w0 = 2.0 * math.pi * fc / rate
        cos_w0 = math.cos(w0)
        alpha = math.sin(w0) / (2.0 * (1.0 / math.sqrt(2.0)))
        a0 = 1.0 + alpha
        self._b0 = (1.0 + cos_w0) / 2.0 / a0
        self._b1 = -(1.0 + cos_w0) / a0
        self._b2 = (1.0 + cos_w0) / 2.0 / a0
        self._a1 = -2.0 * cos_w0 / a0
        self._a2 = (1.0 - alpha) / a0
        self._z1 = 0.0
        self._z2 = 0.0

    def step(self, x):
        y = self._b0 * x + self._z1
        self._z1 = self._b1 * x - self._a1 * y + self._z2
        self._z2 = self._b2 * x - self._a2 * y
        return y
