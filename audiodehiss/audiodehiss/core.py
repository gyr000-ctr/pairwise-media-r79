"""audiodehiss 核心实现：谱减 + 噪声底估计的嘶声消除（仅标准库）。

算法概述
--------
1. 分帧（periodic Hann 窗 + hop 重叠），零填充到 2 的幂做 radix-2 FFT。
2. 噪声底：按帧能量取最低分位（默认 20%）的帧，对其幅度谱逐 bin 取平均。
3. 谱减：功率域减去 ``over_sub`` 倍噪声功率，负值钳制为 0（不产生负能量），
   相位保留，增益形式为 ``sqrt(max(P - over_sub*Pn, 0) / P)``。
4. 逆 FFT + 重叠相加（用窗平方和归一化），输出裁剪到 [-1, 1]。

性能：正/逆变换均把两个实帧打包进一个复 FFT，FFT 表预计算，
1e6 样本（frame=256, hop=128）在本机约 1 秒量级。
"""

import math
import multiprocessing as _mp
import os
from concurrent.futures import ProcessPoolExecutor
from heapq import nsmallest
from itertools import accumulate
from operator import mul

__all__ = ["Dehiss", "InvalidOverSubError", "MAX_OVER_SUB", "FLOOR_QUANTILE"]

#: 过度抑制比上限（超出即钳制到该值）
MAX_OVER_SUB = 8.0
#: 估计噪声底时使用的最低能量帧分位
FLOOR_QUANTILE = 0.2
_EPS = 1e-12
#: 启用多进程的最小样本数
_MP_MIN_SAMPLES = 1 << 18


class InvalidOverSubError(ValueError):
    """过度抑制比非法（非实数、非有限或 <= 0）时的可区分报错。"""


def _next_pow2(n):
    p = 1
    while p < n:
        p <<= 1
    return p


def _fft_tables(n):
    """预计算位反转表与正/逆旋转因子（按级分组）。"""
    logn = n.bit_length() - 1
    rev = [0] * n
    for i in range(1, n):
        rev[i] = (rev[i >> 1] >> 1) | ((i & 1) << (logn - 1))
    fwd, inv = [], []
    size = 2
    while size <= n:
        half = size >> 1
        ang = 2.0 * math.pi / size
        fwd.append((size, half,
                    [complex(math.cos(-ang * k), math.sin(-ang * k))
                     for k in range(half)]))
        inv.append((size, half,
                    [complex(math.cos(ang * k), math.sin(ang * k))
                     for k in range(half)]))
        size <<= 1
    return rev, fwd, inv


def _fft(a, rev, stages):
    """就地迭代 radix-2 FFT（a 为复数列表，长度为 2 的幂）。"""
    n = len(a)
    a[:] = [a[i] for i in rev]
    for size, half, tw in stages:
        for s in range(0, n, size):
            i = s
            for w in tw:
                j = i + half
                t = w * a[j]
                u = a[i]
                a[i] = u + t
                a[j] = u - t
                i += 1
    return a


def _mp_chunk(args):
    """多进程 worker：处理一个带上下文的块，返回有效中段。"""
    frame, hop, over_sub, q4h, chunk, skip, count = args
    d = Dehiss(frame, hop, over_sub)
    return d._process_core(chunk, q4h)[skip:skip + count]


class Dehiss:
    """谱减嘶声消除器。

    参数
    ----
    frame : int   帧长（>= 2）
    hop   : int   帧移（1 <= hop <= frame）
    over_sub : float  过度抑制比，须为有限正数；
                      超过 MAX_OVER_SUB 时钳制到 MAX_OVER_SUB。
    """

    def __init__(self, frame, hop, over_sub):
        if isinstance(frame, bool) or not isinstance(frame, int):
            raise TypeError("frame 必须为整数")
        if frame < 2:
            raise ValueError("frame 必须 >= 2")
        if isinstance(hop, bool) or not isinstance(hop, int):
            raise TypeError("hop 必须为整数")
        if not 1 <= hop <= frame:
            raise ValueError("hop 必须满足 1 <= hop <= frame")
        if isinstance(over_sub, bool) or not isinstance(over_sub, (int, float)):
            raise InvalidOverSubError("over_sub 必须为实数")
        if not math.isfinite(over_sub) or over_sub <= 0.0:
            raise InvalidOverSubError(
                "over_sub 必须为有限正数，得到 %r" % (over_sub,))
        self.frame = frame
        self.hop = hop
        self.over_sub = min(float(over_sub), MAX_OVER_SUB)
        self.nfft = _next_pow2(frame)
        # periodic Hann 窗（hop = frame/2 时窗平方和恒定，满足 COLA）
        self._win = [0.5 - 0.5 * math.cos(2.0 * math.pi * i / frame)
                     for i in range(frame)]
        self._win2 = [w * w for w in self._win]
        self._rev, self._fwd, self._inv = _fft_tables(self.nfft)
        self._wins = [w / self.nfft for w in self._win]  # 合成窗含 1/N
        self._nrm_cache = {}  # (nframes, total) -> 窗平方和归一化向量

    # ------------------------------------------------------------------ #
    # 输入校验
    # ------------------------------------------------------------------ #
    @staticmethod
    def _as_floats(samples):
        if isinstance(samples, (str, bytes)):
            raise TypeError("samples 必须为实数序列")
        try:
            x = [float(v) for v in samples]
        except (TypeError, ValueError) as exc:
            raise ValueError("samples 必须为实数序列") from exc
        if not all(map(math.isfinite, x)):
            raise ValueError("samples 含非有限值（NaN/inf）")
        return x

    # ------------------------------------------------------------------ #
    # 噪声底
    # ------------------------------------------------------------------ #
    def _noise_mag(self, x):
        """最低分位帧的平均幅度谱（全 nfft bin，关于 Nyquist 对称）。"""
        frame, hop, nfft = self.frame, self.hop, self.nfft
        n = len(x)
        starts = list(range(0, n - frame + 1, hop)) if n >= frame else [0]
        m = len(starts)
        # 帧能量（前缀和，O(n)）
        ps = list(accumulate(map(mul, x, x), initial=0.0))
        if n < frame:
            ps.extend([ps[-1]] * (frame - n))
        energies = [ps[s + frame] - ps[s] for s in starts]
        k = max(1, int(FLOOR_QUANTILE * m))
        low = nsmallest(k, range(m), key=energies.__getitem__)
        win, rev, fwd = self._win, self._rev, self._fwd
        pad = nfft - frame
        acc = [0.0] * nfft
        zeros = [0.0] * frame
        # 两帧打包进一个复 FFT：|F0| = |C+conj(C')|/2, |F1| = |C-conj(C')|/2
        for j in range(0, len(low), 2):
            s0 = starts[low[j]]
            seg0 = x[s0:s0 + frame]
            if len(seg0) < frame:
                seg0 = seg0 + [0.0] * (frame - len(seg0))
            if j + 1 < len(low):
                s1 = starts[low[j + 1]]
                seg1 = x[s1:s1 + frame]
                if len(seg1) < frame:
                    seg1 = seg1 + [0.0] * (frame - len(seg1))
            else:
                seg1 = zeros
            c = list(map(complex, map(mul, seg0, win), map(mul, seg1, win)))
            c.extend([0j] * pad)
            _fft(c, rev, fwd)
            cr = [z.conjugate() for z in c[:1] + c[:0:-1]]
            acc = [a + 0.5 * (abs(u + v) + abs(u - v))
                   for a, u, v in zip(acc, c, cr)]
        inv_k = 1.0 / k
        return [a * inv_k for a in acc]

    def noise_floor(self, samples):
        """噪声底（单侧幅度谱，长度 nfft//2 + 1，非负）。"""
        x = self._as_floats(samples)
        if not x:
            return [0.0] * (self.nfft // 2 + 1)
        return self._noise_mag(x)[:self.nfft // 2 + 1]

    # ------------------------------------------------------------------ #
    # 谱减主流程
    # ------------------------------------------------------------------ #
    def process(self, samples):
        """对样本做嘶声消除，返回等长浮点列表（裁剪到 [-1, 1]）。"""
        x = self._as_floats(samples)
        n = len(x)
        if n == 0:
            return []
        if n >= _MP_MIN_SAMPLES and (os.cpu_count() or 1) > 1:
            try:
                return self._process_mp(x)
            except Exception:
                pass  # 多进程不可用时回退单进程
        return self._process_core(x, None)

    def _q4h(self, x):
        """4 * 过度抑制比 * 噪声功率（单侧半谱）。"""
        half_n = self.nfft // 2
        return [4.0 * self.over_sub * m * m
                for m in self._noise_mag(x)[:half_n + 1]]

    def _process_mp(self, x):
        """多进程分块处理。块边界按帧对（2*hop）对齐，上下文覆盖
        frame + 2*hop，使每帧的打包伙伴与窗相位和单进程一致，
        结果与单进程逐位相同。"""
        n = len(x)
        q4h = self._q4h(x)
        workers = min(4, os.cpu_count() or 1)
        hop = self.hop
        pair = 2 * hop
        ctx = -(-(self.frame + pair) // pair) * pair
        args = []
        for i in range(workers):
            a = (n * i // workers) // pair * pair
            b = (n * (i + 1) // workers) // pair * pair
            if i == workers - 1:
                b = n
            if b <= a:
                continue
            lo = max(0, a - ctx)
            hi = min(n, b + ctx)
            args.append((self.frame, self.hop, self.over_sub, q4h,
                         x[lo:hi], a - lo, b - a))
        if len(args) < 2:
            return self._process_core(x, q4h)
        # 显式 fork 上下文：worker 无需重新导入 __main__
        with ProcessPoolExecutor(max_workers=len(args),
                                 mp_context=_mp.get_context("fork")) as pool:
            parts = list(pool.map(_mp_chunk, args))
        out = []
        for p in parts:
            out.extend(p)
        return out

    def _process_core(self, x, q4h):
        n = len(x)
        frame, hop, nfft = self.frame, self.hop, self.nfft
        win, win2, wins = self._win, self._win2, self._wins
        rev, fwd, inv = self._rev, self._fwd, self._inv
        pad = nfft - frame

        # 前补一帧零使窗平方和在有效区恒定；尾部补齐覆盖所有样本
        head = frame
        nframes = max(1, -(-(head + n - frame) // hop) + 1)
        total = (nframes - 1) * hop + frame
        buf = [0.0] * head + x
        buf.extend([0.0] * (total - len(buf)))

        # 4 * 过度抑制比 * 噪声功率（逐 bin，单侧后镜像）
        half_n = nfft // 2
        if q4h is None:
            q4h = self._q4h(x)

        # 窗平方和归一化向量（与信号无关，按帧数缓存）
        key = (nframes, total)
        nrm = self._nrm_cache.get(key)
        if nrm is None:
            nrm = [0.0] * total
            for f in range(nframes):
                s = f * hop
                nrm[s:s + frame] = [a + b
                                    for a, b in zip(nrm[s:s + frame], win2)]
            if len(self._nrm_cache) > 8:
                self._nrm_cache.clear()
            self._nrm_cache[key] = nrm

        ola = [0.0] * total
        zeros = [0.0] * frame
        sqrt = math.sqrt

        i = 0
        while i < nframes:
            s0 = i * hop
            w0 = list(map(mul, buf[s0:s0 + frame], win))
            if i + 1 < nframes:
                s1 = (i + 1) * hop
                w1 = list(map(mul, buf[s1:s1 + frame], win))
            else:
                s1 = None
                w1 = zeros
            # 两个实帧打包进一个复 FFT
            c = list(map(complex, w0, w1))
            c.extend([0j] * pad)
            _fft(c, rev, fwd)

            # 拆分谱：F0 = (C+Cr)/2, i*F1 = (C-Cr)/2，其中 Cr[k] = conj(C[N-k])
            cr = [z.conjugate() for z in c[:1] + c[:0:-1]]
            # 单侧计算 4|F0|^2、4|F1|^2 与增益和/差，再镜像（增益实对称）
            ps = [(a.real + b.real) ** 2 + (a.imag + b.imag) ** 2
                  for a, b in zip(c[:half_n + 1], cr[:half_n + 1])]
            pd = [(a.real - b.real) ** 2 + (a.imag - b.imag) ** 2
                  for a, b in zip(c[:half_n + 1], cr[:half_n + 1])]
            # 谱减增益 g = sqrt(max(P - os*Pn, 0)/P)，P=0 时 g=0（负能量钳制为 0）
            gs = [(sqrt((u - q) / u) if u > q else 0.0) +
                  (sqrt((v - q) / v) if v > q else 0.0)
                  for u, v, q in zip(ps, pd, q4h)]
            gd = [(sqrt((u - q) / u) if u > q else 0.0) -
                  (sqrt((v - q) / v) if v > q else 0.0)
                  for u, v, q in zip(ps, pd, q4h)]
            gs = gs + gs[half_n - 1:0:-1]
            gd = gd + gd[half_n - 1:0:-1]
            # 重新打包：C' = g0*F0 + i*g1*F1 = ((g0+g1)*C + (g0-g1)*Cr)/2
            c = [(s * a + d * b) * 0.5
                 for s, d, a, b in zip(gs, gd, c, cr)]
            _fft(c, rev, inv)

            # 重叠相加（实部 -> 帧 i，虚部 -> 帧 i+1）
            ola[s0:s0 + frame] = [o + z.real * w
                                  for o, z, w in zip(ola[s0:s0 + frame], c, wins)]
            if s1 is not None:
                ola[s1:s1 + frame] = [o + z.imag * w
                                      for o, z, w in
                                      zip(ola[s1:s1 + frame], c, wins)]
            i += 2

        out = [ola[k] / nrm[k] if nrm[k] > _EPS else 0.0
               for k in range(head, head + n)]
        return [min(1.0, max(-1.0, v)) for v in out]

    # ------------------------------------------------------------------ #
    # 高频衰减量
    # ------------------------------------------------------------------ #
    def _high_band_energy(self, x):
        """上四分之一频带（单侧）的平均帧功率。"""
        frame, nfft = self.frame, self.nfft
        n = len(x)
        starts = list(range(0, n - frame + 1, self.hop)) if n >= frame else [0]
        win, rev, fwd = self._win, self._rev, self._fwd
        pad = nfft - frame
        lo, hi = nfft // 4, nfft // 2 + 1
        total = 0.0
        for s in starts:
            seg = x[s:s + frame]
            if len(seg) < frame:
                seg = seg + [0.0] * (frame - len(seg))
            c = list(map(complex, map(mul, seg, win), [0.0] * frame))
            c.extend([0j] * pad)
            _fft(c, rev, fwd)
            total += sum(z.real * z.real + z.imag * z.imag for z in c[lo:hi])
        return total / max(1, len(starts))

    def reduction_db(self, samples):
        """高频段能量衰减量（dB，正值表示噪声被压低的量）。"""
        x = self._as_floats(samples)
        if not x:
            return 0.0
        y = self.process(x)
        e_in = self._high_band_energy(x)
        e_out = self._high_band_energy(y)
        return 10.0 * math.log10(max(e_in, _EPS) / max(e_out, _EPS))
