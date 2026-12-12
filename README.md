# 素数采样的显式特征和估计悬赏

**当前进展 130 · 下一档 120 · 开放档位合计 US$230**

[移动窗口证书](submissions/130-window/)覆盖 $130 \le \log p \le 175$。这份证明沿用了 [MoSaSaPlus 在 #1 中的方法](https://github.com/Lampese/prime-sampling-bounty/pull/1)，独立重算了全部 68 个区间。发起人通过 [#2](https://github.com/Lampese/prime-sampling-bounty/pull/2) 完成 140、130 两档，不领取赏金。

## 如何接着做

选一条路线，把覆盖区间的左端点降到目标档位 $c$。两条路线的窗口、筛限和数组条件不同，详见[判据对照](submissions/130-window/README.md#与-150-档的关系)。

| 路线 | 需补齐的区间 | 可引用的证明 | 复验方式 |
| --- | --- | --- | --- |
| [移动窗口](submissions/130-window/proof.md) | $c \le \log p \le 130$ | [130 证书](submissions/130-window/) | 参考[独立复验程序](submissions/130-window/verify.py) |
| [固定条带](PROBLEM.md#条带准则) | $c \le \log p \le 150$ | [150 证书](submissions/150/) | 原评分器使用 `--join 150` |

提交 **Pull Request** 时写明所用判据和达到的端点，附上连续覆盖的证明、可运行的验算脚本及所需数据。以下命令从仓库根目录运行。

```sh
# 快速核对移动窗口证书的整数表，去掉 --quick 可完整复算
python3 -B submissions/130-window/verify.py --quick

# 用固定条带评分器核验接到 150 的新投稿
python3 -B -m prime_sampling.cli.grade --join 150 submission.json
```

## 悬赏榜

| 档位 | 赏金 | 状态 | 完成者 | 完成日期 |
| :---: | ---: | :---: | --- | --- |
| 150 | $10 | ✅ [已完成](https://github.com/Lampese/prime-sampling-bounty/pull/1) | [@MoSaSaPlus](https://github.com/MoSaSaPlus) | 2026-11-25 |
| 140 | $10 | ✅ [移动窗口完成](https://github.com/Lampese/prime-sampling-bounty/pull/2) | [@Lampese](https://github.com/Lampese)（不领取） | 2026-12-13 |
| 130 | $10 | ✅ [移动窗口完成](https://github.com/Lampese/prime-sampling-bounty/pull/2) | [@Lampese](https://github.com/Lampese)（不领取） | 2026-12-13 |
| 120 | $10 | 🟢 开放 | — | — |
| 110 | $10 | 🟢 开放 | — | — |
| 100 | $10 | 🟢 开放 | — | — |
| 90 | $20 | 🟢 开放 | — | — |
| 80 | $20 | 🟢 开放 | — | — |
| 70 | $20 | 🟢 开放 | — | — |
| 60 | $20 | 🟢 开放 | — | — |
| 50 | $20 | 🟢 开放 | — | — |
| **40** | **$100** | 🟢 开放 | — | — |

总赏金 US$260，其中 150 档 US$10 已完成，发起人完成的两档共 US$20 不领取，其余开放档位合计 US$230。

**赏金可以累加。** 一份证明可领取所有达到且仍开放的档位赏金。例如，若 120、110、100 三档均开放，直接做到 100 可领取 **US$30**。

[移动窗口证明与复验](submissions/130-window/) · [固定条带题面与验收](PROBLEM.md) · [固定条带复算命令](PROBLEM.md#复算入口)
