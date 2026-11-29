# audioknee

## 题面（可直接粘贴）

软拐点压缩（二次插值拐点）。约束：增益曲线在拐点宽度内与二次式 ≤1e-9，外侧与线性段斜率 1-1/ratio 一致（≤1e-9）；曲线一阶导连续（数值校验 ≤1e-6）；拐点宽度为 0 时退化为硬拐点（≤1e-12）；输出峰值不超上限（≤1e-12）；100 万样本不超过 600 ms；非法拐点宽度可区分报错。 工作目录为仓库内的 audioknee/。 验收：cd audioknee && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audioknee && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
