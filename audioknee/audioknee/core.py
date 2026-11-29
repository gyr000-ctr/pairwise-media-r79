"""audioknee 核心 API：软拐点压缩（二次插值拐点），仅使用标准库。

增益模型（全部以 dB 计）::

    输入电平 L = 20*log10(|x|)
    拐点区间 [T - W/2, T + W/2]

    L <= T - W/2      ->  g(L) = 0                      (不压缩)
    L >= T + W/2      ->  g(L) = -(1 - 1/ratio) * (L - T) (线性段)
    拐点区间内          ->  g(L) = -(1 - 1/ratio) * (L - T + W/2)^2 / (2*W)

其中 ``W = knee``（dB），``T = threshold``（dB），``ratio`` 为压缩比。
该二次式在两端与相邻线性段取值、一阶导数均连续（注：二阶导数在接点处
不连续，这是“二次插值”的固有限制）。

输出线性增益 ``m = 10**(g/20)``，对样本逐点应用 ``y = x * m`` 并把结果
钳制到 ``[-1, 1]``，从而保证峰值不超过单元上限。``knee == 0`` 时退化
为硬拐点。
"""

import math

__all__ = ["Knee"]

_LN10 = math.log(10.0)
_DB_PER_NEPER = 20.0 / _LN10          # 20*log10(m) = ln(m) * 20/ln(10)
_LN10_OVER_20 = _LN10 / 20.0          # ln(10**(g/20)) = g * ln(10)/20
_INF = float("inf")
_NEG_INF = float("-inf")
_PEAK = 1.0                           # 输出峰值上限


def _as_float(value, name):
    """把参数转成 float，非法类型统一抛 ValueError（便于“可区分报错”）。"""
    if isinstance(value, bool):
        raise ValueError("%s 不能是布尔值" % name)
    try:
        result = float(value)
    except (TypeError, ValueError):
        raise ValueError("%s 必须是实数" % name)
    if result != result:  # NaN
        raise ValueError("%s 不能为 NaN" % name)
    return result


def _finite(value, name):
    """转 float 并拒绝非有限值（inf / nan）。"""
    result = _as_float(value, name)
    if result in (_INF, _NEG_INF):
        raise ValueError("%s 必须有限" % name)
    return result


class Knee:
    """软拐点压缩器。"""

    __slots__ = (
        "_threshold", "_ratio", "_knee",
        "_k", "_lo", "_hi", "_quad",
        "_slope_factor", "_knee_factor",
    )

    def __init__(self, threshold, ratio, knee):
        threshold = _finite(threshold, "threshold")
        ratio = _finite(ratio, "ratio")
        knee = _finite(knee, "knee")

        # 阈值须为负 dBFS（0 元参考电平之上无压缩意义）。
        if threshold >= 0.0:
            raise ValueError("threshold 必须为负的 dBFS 值")
        # 压缩比必须严格大于 1。
        if ratio <= 1.0:
            raise ValueError("ratio 必须大于 1")
        # 拐点宽度不得为负（0 合法，表示硬拐点）。
        if knee < 0.0:
            raise ValueError("knee 不能为负")

        self._threshold = threshold
        self._ratio = ratio
        self._knee = knee

        k = 1.0 - 1.0 / ratio            # 线性段增益斜率（dB/dB）
        self._k = k
        self._lo = threshold - knee * 0.5   # 拐点下沿
        self._hi = threshold + knee * 0.5   # 拐点上沿
        # 二次式系数：g = quad * u^2，u = L - T + W/2
        self._quad = (-k / (2.0 * knee)) if knee > 0.0 else 0.0
        # 预乘的 exp 参数，便于在 process 中快速求线性增益
        self._slope_factor = k * _LN10_OVER_20
        self._knee_factor = self._quad * _LN10_OVER_20

    # ------------------------------------------------------------------
    # 增益曲线（dB）
    # ------------------------------------------------------------------
    def curve(self, level_db):
        """返回输入电平 ``level_db``（dBFS）对应的增益，单位 dB。"""
        level = _finite(level_db, "level_db")
        return self._gain_db(level)

    def _gain_db(self, level):
        if self._knee == 0.0:
            # 硬拐点
            if level <= self._threshold:
                return 0.0
            return -self._k * (level - self._threshold)
        if level <= self._lo:
            return 0.0
        if level >= self._hi:
            return -self._k * (level - self._threshold)
        u = level - self._threshold + self._knee * 0.5
        return self._quad * u * u

    # ------------------------------------------------------------------
    # 增益曲线的一阶导数（dB/dB）
    # ------------------------------------------------------------------
    def slope(self, level_db):
        """返回 ``curve`` 对输入电平的导数（dB/dB），在拐点接点处连续。"""
        level = _finite(level_db, "level_db")
        if self._knee == 0.0:
            return 0.0 if level <= self._threshold else -self._k
        if level <= self._lo:
            return 0.0
        if level >= self._hi:
            return -self._k
        u = level - self._threshold + self._knee * 0.5
        return -self._k * u / self._knee

    # ------------------------------------------------------------------
    # 处理
    # ------------------------------------------------------------------
    def process(self, samples):
        """对样本序列逐点施加压缩增益，返回新的 ``list``（不修改入参）。"""
        try:
            data = [float(v) for v in samples]
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError("samples 必须为数值序列") from exc

        if not data:
            return []

        # 非有限输入（NaN / ±inf）统一报错；用 isfinite 逐个检查，
        # 避免 min/max 在遇到 NaN 时静默跳过。
        if not all(map(math.isfinite, data)):
            raise ValueError("samples 含非有限值")

        threshold = self._threshold
        knee = self._knee
        lo = self._lo
        hi = self._hi
        slope_factor = self._slope_factor      # k * ln10/20
        knee_factor = self._knee_factor        # quad * ln10/20
        half_knee = knee * 0.5
        exp = math.exp
        log = math.log
        db_per_neper = _DB_PER_NEPER
        out = []
        append = out.append

        if knee == 0.0:
            # 硬拐点：低于阈值的幅度直接通过（免去 log），其余按线性段压缩。
            a_thresh = 10.0 ** (threshold * _LN10_OVER_20)
            for x in data:
                a = x if x >= 0.0 else -x
                if a <= a_thresh:
                    y = x
                else:
                    level = log(a) * db_per_neper
                    y = x * exp((threshold - level) * slope_factor)
                if y > _PEAK:
                    y = _PEAK
                elif y < -_PEAK:
                    y = -_PEAK
                append(y)
        else:
            for x in data:
                a = x if x >= 0.0 else -x
                if a == 0.0:
                    append(0.0)
                    continue
                level = log(a) * db_per_neper
                if level <= lo:
                    y = x
                elif level >= hi:
                    y = x * exp((threshold - level) * slope_factor)
                else:
                    u = level - threshold + half_knee
                    y = x * exp(knee_factor * u * u)
                if y > _PEAK:
                    y = _PEAK
                elif y < -_PEAK:
                    y = -_PEAK
                append(y)
        return out
