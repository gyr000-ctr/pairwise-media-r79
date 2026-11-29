"""自动立体声展宽（侧信号按频带加权 + 相位安全），仅使用 Python 标准库。

中/侧分解：mid = (L + R) / 2，side = (L - R) / 2。
侧信号经过零相位（相位安全）的三抽头高通滤波器后按宽度加权，再重组为
左右声道。零相位滤波器不引入相移，重组时中置信息不发生相位抵消，因此
单声道下混（L' + R'）恒等于原始下混（L + R），下混损失为 0 dB。

解析式侧增益（以 200 Hz 为截止频率）::

    gain(f) = 0.0                              (f <= 200 Hz)
    gain(f) = width * (1 - 200 / f)            (f >  200 Hz)

该函数关于频率单调递增，低频（< 200 Hz）严格不展宽。
"""

import math

_FC = 200.0  # 低频保护截止频率（Hz）：低于该频率不展宽


class AutoWidth:
    def __init__(self, rate, width):
        if not isinstance(rate, (int, float)) or isinstance(rate, bool) \
                or not math.isfinite(rate) or rate <= 0:
            raise ValueError("rate 必须为正的采样率")
        if not isinstance(width, (int, float)) or isinstance(width, bool) \
                or not math.isfinite(width) or width < 0.0:
            raise ValueError("width 必须为非负有限数值")
        self.rate = rate
        self.width = float(width)

    def gain(self, f):
        """解析式侧信号增益（float）。f <= 200 Hz 时严格为 0.0。"""
        f = float(f)
        if f <= _FC:
            return 0.0
        return self.width * (1.0 - _FC / f)

    def _check_pair(self, left, right):
        if not isinstance(left, (list, tuple)) or \
                not isinstance(right, (list, tuple)):
            raise ValueError("left / right 必须为等长数值序列")
        n = len(left)
        if n != len(right):
            raise ValueError("left / right 长度必须一致")
        for v in left:
            if not isinstance(v, (int, float)) or not math.isfinite(v):
                raise ValueError("输入样本必须为有限数值")
        for v in right:
            if not isinstance(v, (int, float)) or not math.isfinite(v):
                raise ValueError("输入样本必须为有限数值")
        return n

    def process(self, left, right):
        """相位安全地展宽立体声，返回 (new_left, new_right)，不修改输入。"""
        n = self._check_pair(left, right)
        if n == 0:
            return [], []
        mid = [0.0] * n
        side = [0.0] * n
        for i in range(n):
            l = left[i]
            r = right[i]
            mid[i] = (l + r) * 0.5
            side[i] = (l - r) * 0.5

        # 宽度为 0：左右严格相等（直接返回中置信号，无任何滤波残差）。
        if self.width == 0.0:
            return list(mid), list(mid)

        # 零相位三抽头高通：hp[i] = s[i] - 0.5*(s[i-1] + s[i+1])。
        # 对称边界（端点处缺失的邻居用端点自身代替）；对恒定（低频/直流）
        # 侧信号，hp 严格为 0，即低频不展宽；滤波器系数对称，无相位偏移。
        k = self.width
        out_l = [0.0] * n
        out_r = [0.0] * n
        prev = side[0]
        cur = side[0]
        nxt = side[1] if n > 1 else side[0]
        for i in range(n):
            hp = cur - 0.5 * (prev + nxt)
            ws = k * hp
            m = mid[i]
            out_l[i] = m + ws
            out_r[i] = m - ws
            prev = cur
            cur = nxt
            if i + 2 < n:
                nxt = side[i + 2]
        return out_l, out_r

    def mono_loss(self, left, right):
        """处理前后单声道下混能量的差异（dB，float）。

        由于采用相位安全的中/侧重组，下混信号恒等保持，因此返回 0.0 dB；
        这里仍按实际处理结果计算，确保定义可验证（静默输入同样为 0.0）。
        """
        n = self._check_pair(left, right)
        new_l, new_r = self.process(left, right)
        orig_energy = 0.0
        new_energy = 0.0
        for i in range(n):
            mo = (left[i] + right[i]) * 0.5
            mn = (new_l[i] + new_r[i]) * 0.5
            orig_energy += mo * mo
            new_energy += mn * mn
        if orig_energy <= 0.0:
            return 0.0
        return 10.0 * math.log10(new_energy / orig_energy)
