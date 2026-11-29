# PriorIDENT：三体系统演示

[English](./README.md)

从含噪观测中识别动力学时，有两个关键选择：**字典里放哪些候选项**，以及**怎样构造回归问题**。这个 demo 分别改变 Hamiltonian 先验和弱形式这两个因素，展示它们各自对识别结果的影响。

## 运行方法

在 MATLAB R2025a 中打开仓库目录，运行：

```matlab
results = run_three_body_demo();
```

程序生成一条受扰动的八字形轨迹，并在 **0%、1%、5%、10% 和 25%** 噪声水平下运行四种配置。在同一噪声水平下，四种配置使用完全相同的观测数据。各正噪声档使用同一份高斯噪声样本（随机种子为 `42`），按各状态分量中心化后的均方根（RMS）和对应噪声水平缩放。不需要下载外部数据。

MATLAB 命令行会输出 F1 对比，并列出 5% 和 25% 噪声下的系数误差。完整结果写入 `output/demo_results.csv`；两种 Hamiltonian 先验配置的对比写入 `output/prior_weak_comparison.csv`。

## 四种配置有什么区别？

**Hamiltonian 先验改变候选字典。** 两种 no-prior 配置使用同一组 58 个标量候选函数，分别拟合 18 条状态方程。两种 prior 配置则把这些函数视为标量 Hamiltonian 的候选项 `phi`，通过 `J ∇phi` 构造向量值动力学特征。一个候选项产生的多个状态分量共享同一个系数。例如，一个两体相互作用势项对两个物体产生大小相等、方向相反的力，只需拟合一个系数。

**弱形式改变回归问题。** strong form 直接从采样状态估计时间导数；weak form 通过分部积分把时间导数转移到光滑测试函数上。回归求解器相同，因此在保持 Hamiltonian 字典不变的情况下，对比 `prior/strong` 与 `PriorIDENT` 可以看到弱形式带来的变化。

## 实验结果

下表给出每种配置在各噪声水平下的 F1：

| 配置 | 0% 噪声 | 1% 噪声 | 5% 噪声 | 10% 噪声 | 25% 噪声 |
|---|---:|---:|---:|---:|---:|
| no-prior/strong | 1.000 | 0.667 | 0.338 | 0.266 | 0.042 |
| no-prior/weak | 1.000 | 0.600 | 0.327 | 0.237 | 0.233 |
| prior/strong | 1.000 | 1.000 | 0.857 | 0.857 | 0.593 |
| PriorIDENT | 1.000 | 1.000 | 1.000 | 0.750 | 0.846 |

**Hamiltonian 先验的作用。** 在相同回归形式下对比有无先验的配置。在这组固定噪声样本中，引入 Hamiltonian 先验的配置得到更高的 F1。各方法的 F1 都按各自表示中的参考支持集计算：no-prior 配置对照各方程的真实特征，prior 配置对照真实 Hamiltonian 项。这不是在一套共同的字典坐标上做逐项比较。

**弱形式的作用。** 保持 Hamiltonian 字典不变，对比 `prior/strong` 与 `PriorIDENT`。在 5% 噪声下，PriorIDENT 恢复了全部活跃 Hamiltonian 项，而 `prior/strong` 有漏项。在 25% 噪声下，两者均未完全恢复支持集，但 PriorIDENT 的 F1 更高。在相同的 Hamiltonian 坐标下衡量，PriorIDENT 在这两档的相对系数误差也更小：

| 噪声水平 | prior/strong 相对系数误差 | PriorIDENT 相对系数误差 |
|---|---:|---:|
| 5% | 0.3781 | 0.001472 |
| 25% | 1.347 | 0.2353 |

在 10% 噪声下，`prior/strong` 的 F1 高于 PriorIDENT。这些数值是固定随机种子下的单次演示结果，不是多次试验的平均值，也不意味着弱形式在所有情况下都能改善支持集恢复。

## 文件说明

| 文件 | 用途 |
|---|---|
| [`run_three_body_demo.m`](./run_three_body_demo.m) | 运行五档噪声下的四种配置，并将结果导出为 CSV。 |
| [`buildPaperThreeBodyProblem.m`](./buildPaperThreeBodyProblem.m) | 模拟受扰动的八字形参考轨迹，并提供可复现的含噪观测。 |
| [`three_body_dictionary.m`](./three_body_dictionary.m) | 构造标量候选特征，并为 Hamiltonian 先验配置生成对应的向量值动力学特征。 |
| [`three_body_test_window.m`](./three_body_test_window.m) | 选择时间测试函数的支撑半宽和多项式次数。 |
| [`fit_three_body_cases.m`](./fit_three_body_cases.m) | 构造 strong form 和 weak form 的回归系统，并用同一观测数据拟合四种配置。 |
| [`fitSparseRR.m`](./fitSparseRR.m) | 用 Subspace Pursuit 生成候选拟合，裁剪贡献小的项，再用 RR 准则选择模型。 |
| [`three_body_config.m`](./three_body_config.m) | 定义回归设置与四种配置的名称。 |
| [`supportMetrics.m`](./supportMetrics.m) | 在各模型自己的表示中计算支持集恢复指标和相对系数误差。 |
| [`test_three_body_reproduction.m`](./test_three_body_reproduction.m) | 检查 Hamiltonian 映射、模型选择的边界情况和自适应测试窗。 |
| [`README.md`](./README.md) | 英文说明。 |
| `README.zh-CN.md` | 简体中文说明，即本文件。 |
| [`.gitignore`](./.gitignore) | 忽略生成结果以及本地编辑器或操作系统产生的文件。 |

## 方法来源

- **Weak SINDy — 自适应选择弱形式测试窗。** `three_body_test_window.m` 借鉴 Messenger 和 Bortz 的 [*Weak SINDy for Partial Differential Equations*](https://doi.org/10.1016/j.jcp.2021.110525)（2021）中的频谱截止思路，为时间测试函数选择支撑半宽和多项式次数。
- **WeakIdent — 按贡献度裁剪候选项。** `fitSparseRR.m` 借鉴 Tang 等人的 [*WeakIdent: Weak formulation for identifying differential equation using narrow-fit and trimming*](https://arxiv.org/abs/2211.03134)（2023）提出的 trimming 思路，先移除贡献较小的候选项，再重新拟合。
- **GP-IDENT — 按残差下降选择模型。** 裁剪并重新拟合后，`fitSparseRR.m` 使用 He 等人的 [*Group Projected subspace pursuit for IDENTification of variable coefficient differential equations (GP-IDENT)*](https://arxiv.org/abs/2304.05543)（2023）提出的 Reduction in Residual（RR）准则，从候选模型中选择最终模型。
