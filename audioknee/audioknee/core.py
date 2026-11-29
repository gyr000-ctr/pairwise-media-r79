"""audioknee 核心 API（初始未实现，仅标准库）。"""


class Knee:
    def __init__(self, threshold, ratio, knee):
        """构造"""
        raise NotImplementedError

    def curve(self, level_db):
        """增益"""
        raise NotImplementedError

    def process(self, samples):
        """处理"""
        raise NotImplementedError
