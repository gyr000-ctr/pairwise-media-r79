"""audioexciter 核心 API（仅标准库）。

激励器 = 带通滤波（RBJ 双二阶，峰值增益 0 dB）
        + 奇次谐波生成（奇阶切比雪夫多项式整形，只产生奇次谐波）
        + 等功率干湿混合（dry^2 + wet^2 == 1）。
"""

import math

__all__ = ["Exciter", "InvalidOrderError"]


class InvalidOrderError(ValueError):
    """谐波阶数非法（与其他参数错误可区分）。"""


def _is_num(v):
    return not isinstance(v, bool) and isinstance(v, (int, float)) and math.isfinite(v)


def _odd_shape_coeffs(order):
    """返回整形多项式 P(y) = (1/order) * Σ_{k=1..order} T_{2k-1}(y) 的系数。

    T_n 为第一类切比雪夫多项式。P 是奇函数（只含 y 的奇次幂），
    因此只产生奇次谐波；且 |y| <= 1 时 |P(y)| <= 1，输出有界。
    返回列表 c，c[i] 为 y^(2i+1) 项的系数，共 order 项。
    """
    w = 1.0 / order
    acc = [0.0, w]          # 累加器，下标即幂次；先放入 w * T_1
    t_prev = [1.0]          # T_0 = 1
    t_cur = [0.0, 1.0]      # T_1 = y
    for n in range(1, 2 * order - 1):
        # T_{n+1} = 2*y*T_n - T_{n-1}
        nxt = [0.0] * (len(t_cur) + 1)
        for i, c in enumerate(t_cur):
            nxt[i + 1] += 2.0 * c
        for i, c in enumerate(t_prev):
            nxt[i] -= c
        t_prev, t_cur = t_cur, nxt
        if (n + 1) % 2 == 1:  # 奇数阶 T_{n+1}
            for i, c in enumerate(t_cur):
                if i >= len(acc):
                    acc.extend([0.0] * (i + 1 - len(acc)))
                acc[i] += w * c
    return [acc[2 * i + 1] if 2 * i + 1 < len(acc) else 0.0 for i in range(order)]


class Exciter:
    """激励器：带通 + 奇次谐波 + 等功率干湿混合。"""

    def __init__(self, rate, freq, q, order):
        if not _is_num(rate) or rate <= 0:
            raise ValueError("rate 必须为正数")
        if not _is_num(freq) or not 0.0 < freq < rate / 2.0:
            raise ValueError("freq 必须在 (0, rate/2) 区间内")
        if not _is_num(q) or q <= 0.0:
            raise ValueError("q 必须为正数")
        if isinstance(order, bool) or not isinstance(order, int) or order < 1:
            raise InvalidOrderError("order 必须为 >= 1 的整数")
        self.rate = float(rate)
        self.freq = float(freq)
        self.q = float(q)
        self.order = order
        # RBJ 双二阶带通（恒定 0 dB 峰值增益）
        w0 = 2.0 * math.pi * self.freq / self.rate
        alpha = math.sin(w0) / (2.0 * self.q)
        a0 = 1.0 + alpha
        self._b0 = alpha / a0
        self._b2 = -alpha / a0
        self._a1 = -2.0 * math.cos(w0) / a0
        self._a2 = (1.0 - alpha) / a0
        # 奇次谐波整形多项式系数（y^1, y^3, ..., y^(2*order-1)）
        self._coeffs = _odd_shape_coeffs(order)

    def bandwidth(self):
        """带宽：由中心频率与 Q 决定的解析式 freq / q。"""
        return self.freq / self.q

    @staticmethod
    def _checked(samples):
        data = []
        for v in samples:
            if not _is_num(v):
                raise ValueError("采样必须为有限数值")
            data.append(float(v))
        return data

    def _wet(self, data):
        """湿声链路：带通滤波 + 奇次谐波整形（不含干湿混合）。"""
        b0 = self._b0
        b2 = self._b2
        a1 = self._a1
        a2 = self._a2
        coeffs = self._coeffs
        x1 = x2 = y1 = y2 = 0.0
        out = []
        ap = out.append
        for x in data:
            y = b0 * x + b2 * x2 - a1 * y1 - a2 * y2
            x2 = x1
            x1 = x
            y2 = y1
            y1 = y
            if y > 1.0:
                y = 1.0
            elif y < -1.0:
                y = -1.0
            u = y * y
            s = 0.0
            for c in reversed(coeffs):
                s = s * u + c
            ap(s * y)
        return out

    def process(self, samples, mix):
        """处理：等功率干湿混合，返回新的 float 列表，不修改输入。"""
        if isinstance(mix, bool) or not isinstance(mix, (int, float)):
            raise ValueError("mix 必须为数值")
        if not 0.0 <= mix <= 1.0:  # NaN 也会在此被拦截
            raise ValueError("mix 必须在 [0, 1] 区间内")
        data = self._checked(samples)
        if mix == 0.0:
            # 纯干声：精确返回输入（仅做有界截断）
            return [v if -1.0 <= v <= 1.0 else (1.0 if v > 1.0 else -1.0)
                    for v in data]
        theta = mix * (math.pi / 2.0)
        dry_g = math.cos(theta)
        wet_g = math.sin(theta)  # dry_g^2 + wet_g^2 == 1（误差 <= 1e-12）
        wet = self._wet(data)
        out = []
        ap = out.append
        for x, w in zip(data, wet):
            v = dry_g * x + wet_g * w
            if v > 1.0:
                v = 1.0
            elif v < -1.0:
                v = -1.0
            ap(v)
        return out

    def even_ratio(self, samples):
        """偶次谐波能量比：偶函数分量能量 / 湿声总能量。

        对湿声链路 f 做奇偶分解：偶次谐波分量 = (f(y) + f(-y)) / 2。
        整形多项式为严格奇函数，因此偶次谐波能量为 0（<= -40 dB）。
        """
        data = self._checked(samples)
        wet_pos = self._wet(data)
        wet_neg = self._wet([-v for v in data])
        num = 0.0
        den = 0.0
        for p, n in zip(wet_pos, wet_neg):
            e = 0.5 * (p + n)
            num += e * e
            den += p * p
        if den <= 0.0:
            return 0.0
        return num / den
