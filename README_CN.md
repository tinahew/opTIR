# OpTIR-Py

大肠杆菌翻译起始区（TIR）优化器 —— 基于 [Yin et al. (2014)](https://doi.org/10.1016/j.bbrc.2014.10.148) 的 OpTIR 工具 Python 复现。

[English Documentation](README.md)

## 概述

OpTIR-Py 通过优化 mRNA 翻译起始区（TIR）的二级结构来提高大肠杆菌中外源蛋白的表达水平。它枚举目标蛋白第 2–12 位氨基酸的同义密码子组合，计算每条候选 TIR 的最小自由能（ΔG），并按 ΔG 排序——二级结构越不稳定（ΔG 越高），核糖体越容易解开，表达水平越高。

**主要特性：**

- 🧬 两阶段密码子枚举：优先使用偏好密码子，无解时启用稀有密码子
- ⚡ 并行 ΔG 计算（`ProcessPoolExecutor`），支持早停机制
- 📊 GUI 内置 RNA 二级结构可视化（圆形图，碱基彩色标注）
- 🌐 中英文双语界面，运行时一键切换
- 💻 同时提供 CLI 和 PySide6 GUI 两种界面

## 安装

### 前置依赖

- Python ≥ 3.9
- [ViennaRNA](https://www.tbi.univie.ac.at/RNA/)（推荐，提供精确的 ΔG 和结构输出）或 `seqfold`（备选，仅 ΔG）

### 从源码安装

```bash
git clone https://github.com/your-org/optir-py.git
cd optir-py
pip install .
```

### 使用 ViennaRNA（推荐）

```bash
conda install -c conda-forge viennarna
pip install .
```

### 开发模式安装

```bash
pip install -e ".[dev]"
```

## 快速开始

### 命令行 (CLI)

```bash
# 基本用法
optir --aa MVRSSSRTPSDK --vector "pET-28a(+)" --threshold -6 --top 10

# 完整参数
optir \
  --aa MVRSSSRTPSDK \
  --vector "pET-28a(+)" \
  --threshold -3.0 \
  --top 50 \
  --allow-rare \
  --workers 4 \
  --output results.csv \
  --max-combinations 5000000 \
  --early-stop
```

### 图形界面 (GUI)

```bash
optir-gui
```

或直接运行：

```bash
python -m optir.gui.main_window
```

**GUI 功能：**

1. 输入目标蛋白的前 12 个氨基酸，选择表达载体
2. 配置 ΔG 阈值等参数
3. 点击**开始计算**运行优化
4. 点击任意结果行，右侧面板实时显示 RNA 二级结构图
5. 通过**语言**菜单在中英文之间切换
6. 支持导出 CSV 或 FASTA 格式结果

## 输入参数

| 参数 | 说明 |
|---|---|
| **蛋白序列** | 目标蛋白前 12 个氨基酸（必须以 M 开头） |
| **载体** | 表达载体（决定上游 35 nt 序列） |
| **ΔG 阈值** | 仅保留 ΔG > 阈值的候选（默认：−3.0 kcal/mol） |
| **允许稀有密码子** | 偏好密码子无解时，启用稀有密码子重新搜索 |
| **保留前 N 个** | 最多返回的候选数（默认：50） |

## 支持的载体

| 载体 | 上游序列 (35 nt, RNA) |
|---|---|
| pET-28a(+) | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| pET-21a(+) | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| pET-22b(+) | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| pET-15b | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| pGEX-4T-1 | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| pBAD/His | `AAUAAUUUUGUUUAACUUUAAGAAGGAGAUAUACC` |
| Custom | 用户自定义 |

## 输出

每条候选包含：

- **排名** — 按 ΔG 降序排列（ΔG 越高 = 越不稳定 = 越利于表达）
- **ΔG (kcal/mol)** — 71 nt TIR 的最小自由能
- **稀有密码子** — 是否使用了稀有密码子
- **稀有位置** — 哪些位置使用了稀有密码子
- **DNA 序列** — 71 nt TIR 的 DNA 格式
- **RNA 序列** — 71 nt TIR 的 RNA 格式

## 算法原理

```
TIR 区域:  -35 ... -1 | +1 ... +36
           上游 35nt  | AUG + 33nt = 共 71 nt

1. 枚举第 2–12 位氨基酸的同义密码子组合
   （第 1 位固定为 AUG）
2. 将每种密码子组合与载体上游序列拼接为 71 nt TIR
3. 使用 ViennaRNA（或 seqfold 备选）计算 ΔG
4. 按 ΔG 阈值筛选候选；按 ΔG 降序排列
5. 若偏好密码子无候选且允许稀有密码子 → 用全部密码子重新枚举
```

## 算法细节

### 两阶段枚举

1. **第一阶段（仅偏好密码子）：** 使用 Yin 等人表 1 中的 46 个偏好密码子，限制搜索空间并避免可能造成翻译停顿的稀有密码子。

2. **第二阶段（稀有密码子，必要时）：** 若第一阶段在 ΔG 阈值以上无候选，则在敏感位置（默认：第 2–6 位，靠近 5' 端）启用稀有密码子。最后手段是所有位置均可使用稀有密码子。

### 早停机制

启用 `--early-stop`（默认）后，当收集到 `top_n × 5` 个候选时即停止枚举，避免在大型搜索空间中进行不必要的计算。

### 并行计算

ΔG 计算通过 `ProcessPoolExecutor` 分布到多个 CPU 核心。LRU 缓存（200K 条目）避免对重复 TIR 序列的重复计算。

## 示例：TNF-α 优化

```python
from optir.engine import OpTIRParams, run_optir

params = OpTIRParams(
    aa_seq="MVRSSSRTPSDK",
    vector="pET-28a(+)",
    dg_threshold=-6.0,
    top_n=10,
)

results = run_optir(params)
for i, r in enumerate(results, 1):
    print(f"#{i}  ΔG = {r.delta_g:.2f}  {r.dna_sequence}")
```

## 测试

```bash
pip install -e ".[dev]"
pytest
```

## 引用

如果在研究中使用 OpTIR-Py，请引用：

> Yin, J., Wang, J., Li, G., & Lin, G. (2014). An alternative method of enhancing the expression level of heterologous proteins in *Escherichia coli*. *Biochemical and Biophysical Research Communications*, 455(1–2), 198–204. https://doi.org/10.1016/j.bbrc.2014.10.148

## 许可证

MIT License。详见 [LICENSE](LICENSE)。

## 免责声明

⚠ 本工具仅供研究使用。所有预测的 TIR 序列在投入生产前必须经过湿实验验证。
