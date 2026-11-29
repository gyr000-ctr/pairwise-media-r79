"""audiowidth 核心 API（初始未实现，仅标准库）。"""


class AutoWidth:
    def __init__(self, rate, width):
        """构造"""
        raise NotImplementedError

    def gain(self, f):
        """频带增益"""
        raise NotImplementedError

    def process(self, left, right):
        """处理"""
        raise NotImplementedError
