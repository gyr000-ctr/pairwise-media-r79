# audioexciter

## 题面（可直接粘贴）

激励器（带通 + 谐波 + 干湿）。约束：带通中心频率与 Q 决定带宽且与解析式 ≤1e-9；谐波阶数可配且只生成奇次（偶次能量比 ≤-40 dB）；干湿等功率混合（平方和 1，≤1e-12）；输出有界；100 万样本不超过 600 ms；非法阶数可区分报错。 工作目录为仓库内的 audioexciter/。 验收：cd audioexciter && python -m pytest tests -q。 实现只允许使用 Python 标准库。

## 运行方式

```bash
cd audioexciter && python -m pytest tests -q
```

初始 15 failed（实现前）。仅使用 Python 标准库。

## 字段

- 所属领域：游戏、图形与多媒体
- 子方向：音视频处理
- 任务类型：Bugfix
- 语言/框架：Python 3, pytest
- 环境可复现等级：无外部依赖
