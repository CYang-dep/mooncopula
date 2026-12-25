# 独立数值预期

测试向量由 `scripts/generate_oracle.py` 生成，固定 Python 依赖见 `scripts/oracle-requirements.txt`。生产库不依赖 Python。CI 重新生成并与提交向量比较；生成文件不计入生产源码规模。

- statsmodels 0.14.5：Clayton/Gumbel CDF 与密度，固定种子 Clayton 样本。
- Python Decimal 80 位十进制运算：Frank CDF、密度、条件概率，正负分支以及 1e-10 附近边界；用于避开普通双精度参考自身的消减误差。
- SciPy 1.16.2：Kendall tau-b、Spearman、平均秩（本库除以 n+1）、KS、Cramer-von Mises；有界最优化 statsmodels 对数似然。
- 独立手算：独立模型事件分解、Checkerboard 边缘、Wilson 区间、type-7 分位数、经验计数和所有旋转的微分/积分不变量。

来源：
- https://www.statsmodels.org/stable/distributions.html#copula
- https://docs.scipy.org/doc/scipy/reference/stats.html
- https://docs.python.org/3/library/decimal.html

数学公式原创实现；没有移植上述软件源码。固定合成数据由本项目脚本创建，无第三方真实个人数据。参考通过不代表任意极端输入均有相同误差保证；公开 API 在数值失败时返回明确异常，未返回伪造的收敛结果。向量容差按具体量设置，CDF 绝对误差 2e-9、log-density/Frank conditional 2e-8；不将这些测试范围外推为全域定理。


### 跨平台复现检查

`generate_oracle.py --check` 对调用结构、样本输入和断言容差保持严格一致，仅外部计算的参考结果允许 `rel_tol=1e-13`、`abs_tol=2e-15` 的末位舍入预算。该预算远小于对应数学断言的容差，不改变 MoonBit 数值用例；避免不同平台 libm 的末位差异被误判为向量漂移。`python -m unittest discover -s scripts -p test_oracle_check.py` 验证舍入接受、真实结果漂移、输入、容差、函数或样本篡改及缺失断言拒绝。

## 数值缺陷与同根因回归（0.1.4）

- `email_regression_wbtest.mbt` 保存负 Clayton、跨零 Frank、独立上尾非零概率等原始复现及退化/支持集边界测试。
- `generate_tail_oracle.py` 从定义方程以 **500 位 Decimal** 运算生成 CDF、四象限、任一超越、矩形及负参数密度向量；输入用 `Decimal.from_float` 保留实际 binary64 值，不先十进制理想化。22 组模型参数 × 四旋转 × 六阈值，另有窄矩形、接近负 Clayton 奇异端点和负参数密度。包括 `1e-40` 阈值及约 `1e-80` 的非零事件。
- 新尾部断言使用相对预算 `2e-7` 加 8 个最小次正规 ULP (`4e-323`)，**非零参考强制结果大于零**，不使用可能接受错误零值的 `1e-9` 绝对预算。`--check` 对数值文本精确比较，仅忽略格式和注释；不借放宽参考漂移来接受尾部归零。
- `generate_fit_oracle.py` 使用固定种子 20261205、每族 192 个合成样本，以 60 位 Decimal 计算闭式条件反解，再转换为 binary64，避免平台数学库对输入末位的影响。独立生成负 Clayton/Frank 数据，用 SciPy 的独立定义式似然优化作对照；包含默认负参数拟合、零端点和跨零拟合。Clayton 对照限定在 [-0.49,0]，**不**据此证明整个负区间具有正则 MLE 或全局收敛。优化器参数允许 `2e-5`、对数似然 `1e-7` 的断言误差。

公开原始公式参考：
- https://www.statsmodels.org/stable/_modules/statsmodels/distributions/copula/archimedean.html （定义式与负 Clayton 参数域；生产代码未复制其实现）
- https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.minimize_scalar.html

上述参考是测试范围的独立证据，不是全域误差界。奇异 Clayton -1 没有二维普通密度；数值不可分辨、积分预算用尽、重现期溢出都应显式失败，而不是返回伪造的零风险/有限重现期。旧版 0.1.3 不包含本轮修复。

`rotation_limits_wbtest.mbt` 直接检验反射后的条件阶跃、独立极限与尾部主项。负 Clayton θ = −1/2 时，R90 的支持量为 `S = sqrt(1-u) + sqrt(v) − 1`，支持内条件分布为 `S/sqrt(1-u)`，密度为 `1/(2 sqrt((1-u)v))`。测试分别取支持内外点。`fit_wbtest.mbt` 对单调样本检查拟合端点严格相等，不以浮点容差放过越界。

## 边界回归的独立预期

`acceptance_wbtest.mbt` 使用合成观测、手算序统计量、条件分布定义与 Python Decimal 高精度数值，不依赖生产函数生成断言。反射坐标按原始 binary64 输入精确转为 Decimal 后再取补数。例如 R180 Gumbel 的下侧概率为 `u+v-1+exp(-((−ln(1-u))^θ+(−ln(1-v))^θ)^(1/θ))`，用 100 位精度计算基准。R90 Clayton 的密度在基坐标 `(1-u,v)` 上按解析密度求值。其他不变量包括 `F⁻¹(F(x))=x`（样本取值）、奇异阶跃的广义逆、Frank 对称中心、两点样本标准差 `|a-b|/sqrt(2)` 以及棋盘平滑的均匀边缘。以上是有限输入对照，不是全域误差保证。
