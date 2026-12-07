# 阶段 1：代码审阅

审阅对象：[`BenAuxier/long_term_balancing`](https://github.com/BenAuxier/long_term_balancing) commit `f7ffb5a`，目录 `extract_allele/Scripts/input_merged_region/`（15 个 .py，约 5,300 行，另有 `not_used/` 9 个旧脚本）。

| 文档 | 内容 |
|---|---|
| [01_code_structure.md](01_code_structure.md) | 文件清单、模块调用图、函数调用树（Mermaid）、入口 |
| [02_data_flow.md](02_data_flow.md) | 从输入到最终输出的数据流图（Mermaid）+ 26 个中间文件明细 |
| [03_pipeline_logic.md](03_pipeline_logic.md) | 每一步的外部工具、参数、阈值（带行号）和生物学含义 |
| [04_run_analysis_parameters.md](04_run_analysis_parameters.md) | `run_analysis.py` 参数表 + 写死在函数里的隐含参数 |
| [05_issues.md](05_issues.md) | 问题清单：硬编码路径、28 个潜在 bug、死代码、重复逻辑、性能、方法与代码差异、需要你确认的问题 |
| [06_method_explained.md](06_method_explained.md) | 用通俗语言重讲方法原理 |
| [07_paper_code_mapping.md](07_paper_code_mapping.md) | 论文 ↔ 代码对照（**待你提供论文后补全**） |

## 最重要的几点

1. **流程本身逻辑清楚，可以跑。** 主流程只依赖同目录模块和 datasets / minimap2 / samtools / bedtools / AUGUSTUS / clinker / InterProScan。需要 **Python ≥ 3.12**（`merge_region.py:207`）。
2. **两个会改变结果的 bug 已用最小例子验证**：上游侧翼窗口错位一位，把候选区第一个基因当成了上游侧翼（B1）；contig 名按 `_` 截断后用子串匹配提取序列，带下划线的 contig 名会取错序列（B2）。
3. **复现性**：clinker/InterPro 的菌株抽样没有随机种子（B10），阶段 2 的 baseline 需要先固定种子，否则阶段 3 无法逐项对比。
4. **参考菌株可能被重复计数**：只排除了 GCF accession，若列表里有 Af293 的 GCA，会被算进 N 并参与比对（B6）。阶段 2 选 10 个 assembly 时会避开。
5. **性能**：逐碱基过滤和逐基因平均深度两步是纯 Python 的 O(n×m) 循环，100 个基因组时会是瓶颈。

阶段 2 开工前需要你回答的问题见 [05_issues.md 的 G 节](05_issues.md#g-需要你回忆或确认的细节)。
