# audiodehiss

## 题面（可直接粘贴）

嘶声消除（谱减 + 噪声底估计）。约束：噪声底由最低分位帧估计且与解析式 ≤1e-9；谱减后不得产生负能量（钳制，≤1e-12）；高频噪声下降 ≥10 dB 而语音段能量损失 ≤0.5 dB；过度抑制比可配并钳制；100 万样本不超过 800 ms；非法抑制比可区分报错。 工作目录为仓库内的 audiodehiss/。 验收：cd audiodehiss && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiodehiss && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
