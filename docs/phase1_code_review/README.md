# 阶段 1：代码审阅

- 代码：[`BenAuxier/long_term_balancing`](https://github.com/BenAuxier/long_term_balancing) commit `f7ffb5a`，目录 `extract_allele/Scripts/input_merged_region/`（15 个 .py，约 5,560 行；另有 `not_used/` 9 个旧脚本）。只 clone 阅读，没有做任何修改。
- 论文：Zhaoqi Leng, *Genome-wide depth-based identification of long-term balancing selection in fungi reveals its unexplored genomic features*, MSc thesis, WUR, 2026-01-19（第 2 节方法，p9–13；另参考了结果和讨论部分）。
- 证据标记：**[代码]** 读代码；**[已验证]** 实际运行过最小例子；**[论文 pN]** 论文原文；**[文档]** 工具文档；**[推测]** 我的推断，附验证方法。

| 文档 | 内容 |
|---|---|
| [01_code_structure.md](01_code_structure.md) | 文件清单、模块调用图、函数调用树（Mermaid）、入口 |
| [02_data_flow.md](02_data_flow.md) | 从输入到最终输出的数据流图（Mermaid）和 26 个中间文件的明细 |
| [03_pipeline_logic.md](03_pipeline_logic.md) | 每一步用到的外部工具、参数、阈值（带行号）和生物学含义（引用论文） |
| [04_run_analysis_parameters.md](04_run_analysis_parameters.md) | `run_analysis.py` 参数表，以及写死在函数里的隐含参数 |
| [05_issues.md](05_issues.md) | 问题清单：硬编码路径、29 个潜在 bug、死代码、重复逻辑、性能、论文与代码不一致（F1–F11）、需要你确认的问题 |
| [06_method_explained.md](06_method_explained.md) | 用通俗语言重讲方法原理，附论文主要结果 |
| [07_paper_code_mapping.md](07_paper_code_mapping.md) | 论文方法与代码逐项对照（33 + 9 项） |

## 最重要的几点

1. **代码就是写论文时的版本。** 论文日期（2026-01-19）之后，`run_analysis.py` 的修改全是注释；其他主流程模块的最后修改都在论文之前 [已核对 git 历史]。
2. **深度区间是 20–80%，不是 30–60%。** 论文 p10 和代码 `run_analysis.py:112-113` 一致。
3. **论文与代码有 5 处阈值或设置不一致**，都在 idiomorph 注释这一步和侧翼过滤：保守侧翼基因 identity 80% vs 85%、比例 80% vs 60%，同源 identity 30% vs 40%，PROSITE vs Pfam，以及侧翼深度过滤“或”的含义（`05` F1–F5）。需要你决定以哪个为准。
4. **两个会改变结果的代码 bug，已用最小例子验证**：一是上游侧翼窗口错位一位，把候选区第一个基因当成了上游侧翼（B1）；二是 contig 名被截断后又用子串匹配，名字带下划线的 contig 会被提取错（B2）。按规则 2，修复前需要你同意。
5. **复现性**：clinker 和 InterPro 用的菌株是随机抽的，没有固定随机种子（B10），所以阶段 2 跑出的 baseline 无法在阶段 3 逐项复现。固定种子不改变算法，但会决定抽中哪些菌株，因此也要你确认。
6. **预期**：论文 p19 显示 10–20 个基因组时 FDR >0.1，所以阶段 2 用 10 个基因组时，候选数量和组成会与论文中 A. fumigatus 的 65 个候选基因有明显差别。
