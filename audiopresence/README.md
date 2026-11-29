# audiopresence

## 题面（可直接粘贴）

临场感提升（高频搁架 + 谐波合成）。约束：高架增益与解析传递函数 ≤1e-9；谐波由全波整流加带通生成且不引入直流（均值 ≤1e-9）；高频能量提升 ≥3 dB 而中频变化 ≤0.5 dB；跨缓冲状态连续；100 万样本不超过 600 ms；非法增益可区分报错。 工作目录为仓库内的 audiopresence/。 验收：cd audiopresence && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audiopresence && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
