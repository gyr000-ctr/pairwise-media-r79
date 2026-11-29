"""audiodehiss 核心 API（初始未实现，仅标准库）。"""


class Dehiss:
    def __init__(self, frame, hop, over_sub):
        """构造"""
        raise NotImplementedError

    def noise_floor(self, samples):
        """噪声底"""
        raise NotImplementedError

    def process(self, samples):
        """处理"""
        raise NotImplementedError
