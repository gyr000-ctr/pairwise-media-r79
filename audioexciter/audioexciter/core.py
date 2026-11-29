"""audioexciter 核心 API（初始未实现，仅标准库）。"""


class Exciter:
    def __init__(self, rate, freq, q, order):
        """构造"""
        raise NotImplementedError

    def bandwidth(self):
        """带宽"""
        raise NotImplementedError

    def process(self, samples, mix):
        """处理"""
        raise NotImplementedError
