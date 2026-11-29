# audiowidth

## 题面（可直接粘贴）

自动宽度（侧信号按频带加权 + 相位安全）。约束：低频（<200 Hz）不展宽（增益差 ≤1e-12）；侧信号增益随频率单调递增且与解析式 ≤1e-9；单声道下混损失 ≤0.3 dB；宽 0 时左右严格相等（≤1e-12）；100 万样本不超过 600 ms；非法宽度可区分报错。 工作目录为仓库内的 audiowidth/。 验收：cd audiowidth && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiowidth && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
