# MoonCopula（月依存）

纯 MoonBit 的二维 Archimedean Copula 建模库：把配对观测转换为秩分布，拟合并比较依赖模型，计算联合事件概率，再将条件场景还原为原始量纲。版本 `0.1.10`，模块 `CYang-dep/mooncopula`，MIT 许可证。

> 从 0.1.4 升级：修正了经验分位数与条件模拟的档位选择、奇异分布反解、极小尾部概率及样本标准差。自由参数拟合现在会明确拒绝常数边缘，重采样遇到退化样本时会报告对应计划下标。

> 从 0.1.5 升级：拟合区间的两个端点相同表示预先固定参数，AIC/BIC 不计自由参数惩罚；在非零宽区间搜索后恰好选中端点仍计一个参数。包含固定参数候选时，排名和权重可能变化。

> 从 0.1.3 升级：负 Clayton 与跨零 Frank 拟合、尾部概率及旋转边界均有修正。默认搜索范围扩大，旧数据的最佳模型和 AIC 排序可能改变。需要复现历史结果时请保留版本、输入与拟合区间。

它面向需要联合超越概率的环境分析者、需要相关寿命场景的可靠性工程开发者，以及需要可解释模型比较的风险工具开发者。三个完整、固定输入的示例见下文；合成数据仅用于展示计算流程。

## 已实现能力

- 独立、Clayton、Gumbel、Frank 四类二维模型；0/90/180/270 度旋转。
- 闭方形 CDF、开方形密度/对数密度、条件 CDF、带残差及迭代次数的条件反解。
- 正向/逆向 Rosenblatt 变换；模拟均匀数由调用方提供，无隐藏随机状态。
- 稳定平均秩、顺序秩及拒绝并列策略，Kendall tau-b、Spearman rho、有限阈值尾部统计。
- 经验联合分布与矩形概率；无并列数据的 Checkerboard 平滑和均匀边缘。
- 有界伪极大似然拟合、收敛/边界标志、AIC/BIC、显式候选集比较与 AIC 权重。
- 联合/任一超越、混合象限概率、条件超越、重现期、渐近同尾系数。
- 经验边缘的阶梯广义逆与独立的 type-7 线性分位数，原始量纲场景生成。
- 网格差异、Rosenblatt 残差、KS/Cramer-von Mises 描述统计、阈值事件校准与 Wilson 区间。
- 调用方提供索引计划的成对重采样：逐次重新排名和拟合、百分位汇总、边界拟合计数；失败的重复不会被悄悄丢弃。

不提供高维/vine、Gaussian/t、自动边缘分布选择、缺失值清洗、时间序列建模、隐含随机数发生器、显著性 p 值或因果推断。与生态中面向金融 Gaussian/t 相关随机向量的 MonteCarlo 包有不同入口和核心任务；查重依据与限度见 [选题与查重](docs/competition/duplicate-check.md)。

## 环境和安装

**验收要求：`moonc >= 1.0.0-rc3`。** 请运行 `moon version --all`，以 `moonc` 行为准。

- **主验证工具链（RC3）**：`moonc v1.0.0-rc3+59b6157b9`、`moon/moonrun 0.1.20261218 (6ec65ea)`。建议用这套版本复现下方示例。
- **仅作额外兼容性检查**：`moonc v0.10.22+124d61d05`、`moon/moonrun 0.1.20261119 (738607b)`。旧工具链的结果不能代替 RC3 验收。项目使用 `#derive` 属性语法，不承诺兼容 0.10.18。

CI 分别核对两套工具链的 `moon`、`moonc` 和 `moonrun` 版本，并在 `wasm-gc`、`wasm`、`js` 和 Linux `native` 上执行检查、构建、测试和全部示例。运行 `js` 需要 Node.js；不承诺兼容 Windows `native`。

在一个新目录中创建消费者并安装指定版本：

```sh
moon new copula-consumer --user guest --name copula-consumer
cd copula-consumer
moon add CYang-dep/mooncopula@0.1.10
```

若要在新消费者中验证**本地源码**，不要执行上面的 `moon add`。在仅含当前源码目录 `library` 的工作目录下执行以下命令（可将源码复制到该目录，无需改动原仓库）。本地 `moon.work` 使导入指向工作区源码：

```sh
moon new copula-consumer --user guest --name copula-consumer
printf '\nimport { "CYang-dep/mooncopula@0.1.10" }\n' >> copula-consumer/moon.mod
moon work init library copula-consumer
cd copula-consumer
```

在 `cmd/main/moon.pkg` 中导入库：

```moonbit
import { "CYang-dep/mooncopula" }
pkgtype(kind: "executable")
```

将 `cmd/main/main.mbt` 替换为下面的快速开始，然后执行 `moon check`、`moon build`、`moon run cmd/main`。本库运行时仅依赖 MoonBit core，不需要 Python、网络、token 或本地登录。

## 快速开始

```moonbit
///|
fn main raise {
  let model = @mooncopula.Copula::new(@mooncopula.Clayton, 2.0)
  println(model.cdf(0.5, 0.5))
  let inverse = model.inverse_conditional(0.3, 0.9)
  assert_true(inverse.residual <= 1.0e-8)
  println(inverse.value)
}
```

首行 CDF 约为 `0.3779644730092272`。反解同时提供 `value`、`residual`、`iterations`，不能只看结果值忽略收敛情况。示例使用 `fn main raise` 传播错误，调用系统可以捕获 `CopulaError`，区分非法输入、资源预算和数值失败。

## 三个可运行工作流

在全新目录执行下列命令。已有对应版本源码时，直接在仓库根目录运行最后三行：

```sh
git clone https://github.com/CYang-dep/mooncopula.git
cd mooncopula
git checkout v0.1.10
moon run examples/environment
moon run examples/reliability
moon run examples/risk
```

| 用户与输入 | 示例的处理 | 可观察结果 |
|---|---|---|
| 环境分析：12 组模拟降雨/流量 | 平均秩、Gumbel 拟合、联合超越、经验对照、网格诊断 | theta 约 9.80595，阈值 0.8 的联合超越约 0.187031，经验频率 1/12 |
| 可靠性开发：6 组模拟寿命、4 对固定均匀数 | Clayton 逆变换、经验寿命边缘恢复、残差检查 | 场景 `(100,130)`、`(240,410)`、`(400,360)`、`(500,410)`，并打印每次连续反解的残差 |
| 风险工具：8 组配对观测 | 11 候选 AIC 比较、校准、Rosenblatt 诊断、4 个固定重采样计划 | 默认设置下 Clayton-90 的 AIC 约为 -22.99594，联合超越概率约为 0.154940，重采样 4 次 |

**负 Clayton 的结果判读**：当 `theta < -0.5` 时，即使 `converged=true` 且 `at_boundary=false`，拟合仍可能靠近由样本决定的支持边界。保持样本、候选模型和参数区间不变，将各候选的 `FitOptions.tolerance` 从 `1e-6` 收紧到 `1e-9`，重跑 `compare_models`。若 AIC 或排名明显变化，请同时报告两次的容差和联合超越概率，不要只凭 AIC 权重选模型。

浮点末位和近似并列模型的顺序可因平台不同变化。风险示例的四个计划仅验证执行机制，不能据此声称百分位区间具有实际覆盖率；实际应用应由调用方提供符合数据抽样设计的充分重复次数。

## 核心 API 与语义

```moonbit
let uniforms = @mooncopula.pseudo_observations(raw)
let fitted = @mooncopula.fit(@mooncopula.Clayton, uniforms)
assert_true(fitted.converged)
let joint = fitted.model.risk(0.8, 0.9)
let scenarios = fitted.model.scenarios(raw, supplied_uniforms)
```

这段为主函数内的接口片段，`raw` 为配对原始观测，`supplied_uniforms` 为调用方提供的开方形均匀对。完整可运行变量与错误处理见示例。完整公开签名见 [接口文件](pkg.generated.mbti)。

- `ranks` 已经返回秩除以 `n+1` 的值，勿重复归一化。默认平均秩；并列可显式拒绝或按输入次序打破。常数坐标的相关系数无定义。若任一边缘为常数，估计自由依赖参数会报 `InvalidInput`，独立模型和固定参数评估不受此限制。退化的重采样计划会报告从 0 开始的计划编号，不会跳过或伪造拟合结果。
- `EmpiricalMargin::quantile` 选第一个满足 `k/n ≥ p` 的观测（`p=0` 返回最小值）。`scenarios` 直接寻找首个满足 `H(k/n|u) ≥ q` 的寿命档位，避免连续反解在阶梯边界上跨档。`simulate` 返回连续坐标，要求回代概率严格位于 `(0,1)` 且绝对残差不超过 `1e-8`；极端尾部的相对精度仍有限。
- `cdf` 接受 `[0,1]²` 并有精确边缘；密度/似然/模拟输入要求 `(0,1)²`。`conditional(u,v)` 为 `∂C(u,v)/∂u`，不是 `C(u,v)/u`。
- `risk` 的下侧为 `<=`，上侧为 `>`；`rectangle(lo_u,hi_u,lo_v,hi_v)` 对应 `(lo_u,hi_u]×(lo_v,hi_v]`。经验 CDF 有离散边缘；只有无并列的 Checkerboard 平滑保证连续均匀边缘。
- Clayton 参数 `[-1,30]`，Gumbel `[1,20]`，Frank `[-30,30]`。Clayton/Frank 的 `theta=0` 是连续独立极限；也可使用 `independence()`。负 Clayton 按正部支持集计算：支持集外 CDF/密度为零、对数密度为负无穷，而非拒绝整个合法参数区间。
- 默认拟合 Clayton `[-1,30]`、Frank `[-30,30]`，允许负区间、零端点及跨零区间。`standard_candidates()` 的 Frank 正/负候选分别限定 `[0,30]`、`[-30,0]`，包含独立极限；AIC 权重不是模型正确概率。
- Clayton `theta=-1` 是反单调奇异分布：CDF、风险、矩形和尾系数有定义，但没有普通二维密度；`density`/`log_density` 显式报错，拟合跳过这个奇异端点。条件 CDF 是右连续阶跃，包含跳跃点本身；对 `0<q<1`，`inverse_conditional` 返回跳跃点与真实残差 `1-q`，不是连续方程的根。`scenarios` 可按阶跃选档；`simulate` 要求连续反解，因此在此端点抛出 `NumericalFailure`。
- 拟合先扫描 25 个点，再在最优邻域黄金分割；保留端点最优、报告预算耗尽，不保证全局最优。负 Clayton 的支持集依赖参数，尤其 `theta<-0.5` 可能具有非正则/无界的似然边界；`converged` 仅表示搜索区间已达到宽度容差，不证明存在正则全局 MLE、无偏估计或置信区间覆盖率。全区间没有有限似然时明确报错。`at_boundary` 只检查估计值与设定的参数区间端点之差是否在容差内。二维连续边缘被经验排名替代后的似然属于伪似然。
- `risk` 直接求四个象限并在旋转时置换，不把小概率当作 `1-u-v+C` 的舍入残差。矩形优先选消减尺度最小的象限，必要时使用有预算的正密度积分；无法收敛/分辨时显式报错，不将未解概率伪装成零。binary64 下溢与输入分辨率仍是数值限制。
- `return_period(p,period_length)` 返回 `period_length/p`；零概率返回 `None`，解释为平均事件周期需等长、独立且平稳的观测期假设。
- 诊断均为描述量；同样本拟合、排名与序列依赖会影响显著性或区间覆盖。Wilson 区间描述观测 Bernoulli 频率，未包含参数估计不确定性。Bootstrap 百分位并不自动保证覆盖率。
- 每组最多 4096 个观测、候选最多 32 个、网格最多 63×63、重采样 2–128 次且最多 262144 个总抽取。Kendall/tie 统计与经验网格的最坏复杂度为二次；调用者应按工作量选择预算。
- `empirical_tails` 返回观测比例与阈值的比值。有限样本下该比值可超过 1；若比值溢出则报告 `NumericalFailure`，不会静默截断。完整覆盖另一轴的矩形概率直接等于该轴区间宽度。
- 不接受 NaN、无穷、缺失值；接近奇点时密度可下溢，反解可显式报告数值失败。`log_density` 优先于 `density`，不能将测试容差外推为全域精度保证。

## 开发与验证

以下命令在上文检出的完整 Git 仓库中执行；MoonCakes 源码包不包含 Git 历史和 `.github` 工作流。

```sh
moon info
moon fmt --check
moon check --deny-warn
moon build --deny-warn
moon test --deny-warn
moon test --deny-warn --target wasm
moon test --deny-warn --target js
moon test --deny-warn --target native
```

当前源码的 312 个测试用例包含独立数值预期、边界、并列、旋转、预算、拒绝无效输入、所有核心流程及函数不变量。statsmodels / SciPy / 80 位及 500 位 Decimal 的独立向量可重新生成：

```sh
python -m pip install -r scripts/oracle-requirements.txt
python -m unittest discover -s scripts -p test_oracle_check.py
python scripts/generate_oracle.py --check
python scripts/generate_tail_oracle.py --check
python scripts/generate_fit_oracle.py --check
python scripts/audit_source.py
```

Python 仅用于开发验证，要求 3.12。数据、版本与容差来源见 [独立预期](docs/validation/independent-oracle.md)。测试通过不代表数学全域精度、统计假设或无 Bug 的证明。CI 定义见 [v0.1.10 工作流](https://github.com/CYang-dep/mooncopula/blob/v0.1.10/.github/workflows/ci.yml)。

## 结构、许可和 AI 使用

根目录 14 个生产 `.mbt` 文件按概率引擎、变换、秩统计、经验分布、风险、拟合、选择、边缘、场景选档、诊断、重采样、校准拆分；测试与生成测试向量独立，三个 `examples/` 目录为真实消费者入口。设计见 [架构](docs/architecture.md)，发布变更见 [CHANGELOG](CHANGELOG.md)。

本项目为原创方程与算法实现，采用 [MIT](LICENSE)。没有复制 statsmodels、SciPy 或相邻生态包的实现。依赖、参考来源和许可证边界见 [THIRD_PARTY.md](THIRD_PARTY.md)。AI 参与选题研究、实现、测试与文档，参见 [AI 使用说明](AI_USAGE.md)。输入与状态的边界见 [SECURITY.md](SECURITY.md)。
