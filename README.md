<div align="center">

# BiPo212 Agent Benchmark

### 从探测器波形到物理事件：面向科研 Agent 的端到端评测任务

![Version](https://img.shields.io/badge/version-2.0-087e83)
![Windows](https://img.shields.io/badge/observation_windows-200%2C000-15354b)
![Python](https://img.shields.io/badge/Python-3.11%2B-3776ab)
![License](https://img.shields.io/badge/license-GPL--3.0-617586)

**数据筛选 · 形状学习 · 事件关联 · 精细拟合 · 独立真值评分**

[任务题面](tasks/physical-sciences/physics/bipo212-reconstruction/instruction.md) · [中文题面](tasks/physical-sciences/physics/bipo212-reconstruction/instruction.zh.md) · [下载数据](https://github.com/ykwayjm/BiPo212_Reconstruction/releases/tag/v2.0) · [参考解](tasks/physical-sciences/physics/bipo212-reconstruction/solution/solve.py)

</div>

## 为什么研究 BiPo212？

在液体闪烁体中微子探测器中，放射性衰变会产生光信号，与其他物理事例共同进入读出系统。研究这些本底时，需要从大量波形中识别特定衰变过程，再重建其时间与信号强度，为后续的本底分析提供候选样本。

**BiPo212 是一个有鲜明时间结构的例子。** ²¹²Bi 经 β⁻ 衰变产生 ²¹²Po，后者在约 300 ns 的半衰期尺度上发生 α 衰变，最终成为稳定的 ²⁰⁸Pb。探测器因此可能记录到相隔很近的 β、α 两个脉冲。

![BiPo212 衰变链示意：突出 212Bi 经 beta 衰变至 212Po，再经 alpha 衰变至 208Pb 的目标路径](docs/assets/decay_chain.png)

*图 1｜与任务相关的简化衰变链。绿色路径为需要识别的 β→α 级联；灰色路径表示 ²¹²Bi 的另一条衰变分支。*

衰变分支与核素信息参考 [NNDC / ENSDF：²¹²Bi](https://www.nndc.bnl.gov/ensnds/212/Bi/adopted.pdf)、[NNDC / ENSDF：²¹²Po](https://www.nndc.bnl.gov/ensnds/212/Po/adopted.pdf) 及 [INL 衰变图](https://inl.gov/content/uploads/2023/07/bi212_new.pdf)。这里使用约 300 ns 的任务近似。

实际分析中，两个脉冲可能相互重叠，也可能被读出边界切到相邻窗口；其他双脉冲或带肩部的波形，也可能被误认为 BiPo212。要完成识别，需要同时考虑信号形状、统计涨落、探测器响应和跨窗口时间关系。

## 这个 benchmark 考察什么？

本项目将上述科研分析过程整理为一个可执行的 Agent 评测任务。Agent 获得 **20 万个未标注观测窗口**和公开时间参考，需要自行建立分析流程，输出候选级联及重建参数。

| 分析环节 | Agent 需要完成的工作 | 主要难点 |
|---|---|---|
| 数据筛选 | 在大规模波形中保留稀有目标候选 | 弱 β 信号和重叠脉冲容易在粗筛中丢失 |
| 特征与形状学习 | 从未标注观测中估计 β、α 平均形状及位置响应 | 没有现成模板，形状、基线和响应相互影响 |
| 物理假设比较 | 比较单脉冲、双 β、β–α 等解释 | 曲线有两个起伏，不一定对应目标级联 |
| 事件关联 | 识别同窗级联及跨窗 β、α 配对 | 纳秒级时间处理、读出裁剪和重复窗口约束 |
| 精细拟合 | 重建时间、积分电荷及基线 | 拟合曲线接近观测，也可能存在参数偏差 |

任务考察完整的分析过程：数据理解、计算安排、假设检验、数值求解、调试与结果交付。自动验收读取最终的 `candidates.csv`。

## 快速开始

### 1. 获取仓库与数据

```sh
git clone https://github.com/ykwayjm/BiPo212_Reconstruction.git
cd BiPo212_Reconstruction
```

从 [v2.0 Release](https://github.com/ykwayjm/BiPo212_Reconstruction/releases/tag/v2.0) 下载 `BiPo212-v2.0-data.zip`，在仓库根目录解压，保留 `tasks/` 目录结构。完整离线包为 `BiPo212-v2.0-full.zip`。

### 2. 安装依赖并验证附带参考候选

在仓库根目录打开终端，执行：

```sh
cd tasks/physical-sciences/physics/bipo212-reconstruction
python -m pip install -r environment/requirements.txt
python -I -B authoring/tools/check_package.py
```

包检查会核对数据哈希、文件结构、公开输入与私有真值的隔离，并使用当前真值**重新评分附带参考候选**。

### 3. 运行参考解

```sh
python -I -B solution/solve.py environment/data output/reference/candidates.csv
python -I -B tests/test_outputs.py --data-dir environment/data --truth-dir tests --candidates output/reference/candidates.csv --log-dir output/reference/grade
```

第一条命令完成后再执行评分。容器入口及资源配置见 `task.toml`、`environment/Dockerfile`、`solution/solve.sh` 和 `tests/test.sh`。

## 仓库结构

```text
BiPo212_Reconstruction/
├── README.md
├── LICENSE
├── VERSION
├── SHA256SUMS.json
├── docs/
│   ├── generate_figures.py        # README 配图生成脚本
│   └── assets/                    # 衰变链与波形示例图
└── tasks/physical-sciences/physics/bipo212-reconstruction/
    ├── instruction.md            # Agent 英文题面
    ├── instruction.zh.md         # Agent 中文题面
    ├── task.toml                 # 运行与评分环境配置
    ├── environment/              # 公开输入与容器环境
    ├── solution/                 # 参考解
    ├── tests/                    # 独立验证器与隐藏真值
    └── authoring/                # 数据生成工具、证据与校验清单
```

配图由本仓库脚本生成。衰变链图依据所列核数据来源绘制；波形图来自附带合成观测。恢复数据后，可在仓库根目录执行 `python docs/generate_figures.py` 重建配图（额外需要 `matplotlib`）。

## 作者与联系

**杨开为 · Yang Kaiwei**

负责科研问题整理、题面设计、合成数据、参考解、自动评分器及运行分析。

- 邮箱：[kaiweiyang0107@outlook.com](mailto:kaiweiyang0107@outlook.com)
- 个人主页：[github.com/ykwayjm](https://github.com/ykwayjm)
- 项目版本：**2.0.0**
- 许可证：[GNU GPL v3](LICENSE)
