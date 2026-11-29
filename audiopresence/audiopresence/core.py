"""audiopresence 核心 API（初始未实现，仅标准库）。"""


class Presence:
    def __init__(self, rate, gain_db, freq):
        """构造"""
        raise NotImplementedError

    def response(self, f):
        """幅频"""
        raise NotImplementedError

    def process(self, samples):
        """处理"""
        raise NotImplementedError
