# MoonDEA：可复现的数据包络分析

MoonDEA 将可比较单位的投入、产出矩阵转为径向效率、参考同伴和改进目标，并支持跨期生产率与参考集敏感性分析。面向分支运营分析人员、嵌入效率分析的数据平台作者、跨期研究者。核心计算、格式校验和报告均由 MoonBit 实现，无 Python、网络服务或本机求解器运行时依赖。

本版：`usersD609/moondea@0.1.9`，MIT 许可证。结果是相对于选定参考集的描述性效率，不能解释为因果关系或统计显著性。

## 0.1.9 修复内容

- 修正混合计量列在可行边界两侧误选同伴的问题。例：A、B 投入分别为 `(0.089, 3)`、`(0.091, 1)`，产出均为 `2`。另有投入为 `(0.01, 110)`、`(35 * 0.01, 0.5)` 的两个低产出同伴。VRS 下，目标投入 `(0.09, 2)`、产出 `1` 时，产出扩张因子为 `2`，A、B 各占一半。把第二项投入降到 `1.9999999999999998`，外部参考集不可行；若将目标自身加入参考集，扩张因子为 `1`。
- 评估表、参考集和跨期池逐列保留共同换算历史。修正有理数转浮点的舍入、微小加性增益以及均值超出分数范围的问题。公开 API 与数据格式不变。

## 0.1.8 修复内容

- 修正混合精度列引起的错误投影、不可行判定和排名。例：A、B 分别投入 `(0.1, 3)`、`(0.5, 1)`，各产出 `2`；C 投入 `(0.3, 2)`，产出 `1`。即使再加入投入 `(2.000000000000001, 4)`、产出 `0.5` 的 D，VRS 产出导向下 C 仍由 A、B 各一半投影到 `2`，效率 `0.5`，排名第三。
- 同步修正投入导向、精化、加性和方向模型的系数构造。保持原有 API、误差门限和失败状态。明确 CSV 引号内的回车规则。

### 一并交付的 0.1.7 本地修复

修复连续换算单位时的边界误判。例如投入 `381469726.5625` 先乘 `2.62144e-9` 再乘 `1e9`，现在返回合法的 `1e9`。换算结果若比上限大或比下限小一个浮点步长，仍会拒绝。无需改动现有调用方式。

## 0.1.6 修复内容

- 直接读入小数时，若整列能按同一十进制刻度无损往返，就用整数刻度求解。例如将同列的 `2、1、3` 换成 `0.2、0.1、0.3` 后，第一项仍是后两项的中点。不能无损往返时保留二进制数值，不按容差合并相邻观测。
- 加性模型和径向精化使用有理数计算归一化权重，不先把倒数舍入成浮点数，避免极接近的候选同伴被选反。
- JSON 单个数字最长 8192 个字符（含符号、小数点及指数），超限返回 `invalid`。CI 下载固定版本的工具链和 core，并在解压前校验 SHA-256。
- 加性模型直接优化各投入、产出的归一化松弛量，避免大产出掩盖小投入改进。强有效性判断要求同一评估数据集、同一行的精化结果。
- 保留共同换算前的计量值，避免换单位改变共线前沿及排名；修正列跨度和方向分量恰好达到阈值时的误拒。
- CSV 与 JSON 按原始十进制检查测量范围；拒绝越界或下溢的方向分量，要求请求中的参考表及跨期表与评估表列名、顺序一致。

## 0.1.5 修复内容

- 精化时只在原径向最优面上优化松弛量，避免把略微超出投入上限的同伴误选为改善目标。两阶段共享迭代预算。
- 保留列缩放前的线性关系，避免共线观测的次级最优目标因缩放而改变。方向距离的产出残差相对扩张目标计算，避免合法大扩张误报数值失败。

## 0.1.4 修复内容

- `unit`、`budget` 和两层 `schema` 按 JSON 原始数字确认整数性；`10e-1` 合法，不能用极小非零数或多余小数位静默选中另一行。测量值仍按 Double 处理。
- 竞争排名按每组最高分确定同分范围，组内按评估顺序展示；最小值和最大值取实际分数，不根据展示位置推断。
- 独立对照核验每个面板、单位、模型及全部 512 个数值，不接受缺项。

## 已实现功能

- 投入收缩与产出扩张：CRS（CCR）、VRS（BCC）、NIRS、NDRS；评估集可与参考集不同。
- 固定径向最优值的第二阶段松弛量优化；同伴权重、原单位投影、松弛量、残差与强效率。
- 单位无关的归一化加性模型，以及指定投入/产出方向的方向距离。
- 排除自身的超效率、CRS/VRS 规模分解、逐参考单位剔除敏感性。
- 同名单位对齐的两期 CRS 投入型 Malmquist 指数、滚动参考窗口。
- 严格 CSV、版本化 JSON 快照、七种操作的 JSON 请求接口、显式失败与排名报告。
- 重复观测与列动态范围诊断，显式计量单位换算。

当前不提供零/负数据、非期望产出、网络/动态 DEA、权重限制、随机前沿、bootstrap、大规模稀疏求解或图形界面。

## 环境与安装

当前源码和 CI 配置固定官方 `moonc v1.0.0-rc3+59b6157b9`、`moon/moonrun 0.1.20261218` 及配套 core（已发布 0.1.3 的 CI 使用 RC1），满足 `moonc >=1.0.0-rc1`。使用官方 MoonBit 工具链并以 `moon version --all` 核对。支持 wasm-gc、wasm、js、native。JS 需要 Node.js；native 需要平台 C 工具链，Windows 需要 MSVC C++ 工具和 Windows SDK。

在新消费项目中添加精确版本：

```sh
moon new dea-consumer
cd dea-consumer
moon add usersD609/moondea@0.1.9
```

消费主包的 `moon.pkg`：

```moonbit
import { "usersD609/moondea" @dea }
pkgtype(kind: "executable")
```

消费主文件：

```moonbit
///|
fn main {
  let data = @dea.Dataset::new(
    ["A", "B"], [[1.0], [2.0]], [[1.0], [1.0]],
  ).unwrap()
  let result = @dea.input_crs(data, 1, data).unwrap()
  println(result.factor) // 0.5
  println(result.to_json().stringify())
}
```

现代模板的主包通常是 `cmd/main`；替换该包主文件后 `moon run cmd/main`。示例为简洁使用 unwrap；业务代码应匹配 Ok/Err。

## 三个可复现的完整工作流

```sh
git clone https://github.com/usersD609/moondea.git
cd moondea
moon run examples/operations
moon run examples/integration
moon run examples/research
```

1. **运营分析**：读取三区域工时、面积、服务量 CSV，预检范围，计算 CRS 同伴目标并导出排名和完整 JSON。operations 内断言西区效率 0.5、目标工时不超过 2。
2. **数据平台**：CSV 转 JSON 快照，再构造严格 radial 请求得到机器可读结果；错误 schema 返回 invalid。integration 同时验证成功和拒绝路径，无须服务器。
3. **跨期研究**：两期投入减半且名称顺序不同；对齐后生产率指数为 2，分析逐参考单位剔除影响，再构造四观测滚动窗口。research 验证结果后输出。

以上均为独立合成数据，不声称来自真实企业。

## 数据与模型约定

Dataset::new 深复制数据；getter 返回副本。允许 1..128 观测、各 1..16 投入/产出，所有数据有限且严格为正，范围 `[1e-9,1e9]`。名称唯一、不能全为空白、最多 128 UTF-16 code units。评估和参考集的列顺序、含义和计量单位须一致。无列名的 Dataset API 校验维度；JSON 请求的 `reference` 和 `after` 还须逐项匹配 `input_names`、`output_names` 的名称和顺序。行顺序可不同，跨期按单位名称对齐。相同列名不保证单位和业务语义相同。

创建数据集不等于每次求解都可行。目标行与参考集的每列最大值/最小值须不超过 `1e6`。例如 `[0.000013,13]` 在边界上，`[1,1000001]` 可存储但超出求解范围。先用 `diagnose` 预检单表，异参考集仍按每个目标行与参考集的组合检查。方向为 `[0,1]` 的相对比例，至少一项非零；每个非零分量须不小于 `1e-8`，且乘以评估值与该列最大值之比后仍须达到 `1e-8`。仅对计算得到的列跨度和方向乘积分别容许 2 和 3 个相邻浮点步长的边界舍入，不放宽投影约束。

`Dataset::rescale` 会保留原始观测。每列按传入的 `Double` 值精确累乘换算系数，与原始观测相乘后只舍入一次（最近值，中点取偶），再按 `[1e-9,1e9]` 校验本次结果。这里计算的是二进制浮点值的乘积，不是十进制字符串的乘积。长链换算时，每列的系数最多每步增加 53 位有效二进制位。

对每列分别比较评估表和参考集的累计换算系数。系数相同时，使用换算前的值求解，投影和松弛量按当前单位返回；系数不同则按当前数值比较。`select` 保留换算历史；窗口池只对各期系数不同的列从可见值重新起算。CSV 和 schema 1 快照仅保存可见数据，不保存换算历史；需要严格复现换算过程时请另外保留原表和换算系数。

投入模型最小化 theta：`Xλ <= theta*x0, Yλ >= y0`。产出模型最大化 phi：`Xλ <= x0, Yλ >= phi*y0`。λ 非负；VRS 加 sum λ=1，NIRS 加 sum λ<=1，NDRS 加 sum λ>=1。投入分数 theta，产出分数 1/phi；同参考集通常在 (0,1]，跨参考/超效率不适用此范围。

RadialResult.factor 始终为原始 theta 或 phi。同伴投影 Xλ、Yλ 保持原单位；松弛相对于径向目标。radial_refined 最大化归一化松弛总和；`strongly_efficient` 只接受同一 Dataset 实例、同一行的精化结果，拒绝普通径向结果、加性目标以及出现变动或非有限值的因子和松弛量；重建数据集后须重新精化。同伴分解和多重最优目标不唯一，不承诺与其他求解器逐权重一致。

|任务|主要 API|
|---|---|
|径向/二阶段/批量|input_radial、output_radial、radial_refined、evaluate|
|加性/方向改善|additive、directional|
|超效率/规模分解|super_efficiency、scale_efficiency|
|跨期/影响/窗口|malmquist、sensitivity、rolling_windows|
|诊断与报告|diagnose、benchmark_report|

规模分解为 theta_CRS = scale_efficiency * theta_VRS。Malmquist 用 CRS 投入因子，theta_ab 表示 a 期观测对 b 期技术：`M=sqrt((theta10/theta00)*(theta11/theta01))`，大于 1 为该约定下进步；`EC=theta11/theta00`，`TC=sqrt((theta10/theta11)*(theta00/theta01))`，M=EC*TC。两期必须同名同规模，可换行顺序。

sensitivity 的范围包括基线及成功剔除项，失败另列；不是置信区间。`rolling_windows` 接受 1..32 期，窗口宽度介于 1 和期数之间，每个合并参考集最多 128 行。它使用包含当期的尾随窗口；不是动态技术模型。池化参考名使用 `p{period}:r{row}:原名`；若总长度超过128 UTF-16单元，仅保留唯一的 `p{period}:r{row}:` 标识，不截断Unicode，原数据及评估结果单位名保持不变。超效率及异参考模型可能不可行。

## CSV 和 JSON 接口

CSV 首列 unit，接连续 input:变量名，再接连续 output:变量名，变量名称全表唯一。支持 Unicode、引号转义、字段内换行、LF/CRLF；拒绝用单独的 CR 分隔记录（引号内的 CR 保留），也拒绝结束引号后多余字符。数值使用 JSON 十进制语法。CSV 与 JSON 的测量值在原始十进制上核验 `[1e-9,1e9]`，再转为 Double，不接受 NaN、Infinity、空值或千分位。文本最多 262144 code units、含表头129条记录、33列、字段8192字符。

```csv
unit,input:成本,output:服务
东区,2,1
西区,4,1
```

read_csv / PanelTable::to_csv 和 read_json / PanelTable::to_json 保持数据往返，不保留 CSV 原空格/引号格式。JSON 快照：

```json
{"schema":1,"names":["A","B"],"inputs":[[1],[2]],"outputs":[[1],[1]],"input_names":["成本"],"output_names":["服务"]}
```

execute_request / respond 接收以下请求；data 为完整快照，不能是文件路径：

```json
{"schema":1,"operation":"radial","data":{"schema":1,"names":["A","B"],"inputs":[[1],[2]],"outputs":[[1],[1]],"input_names":["成本"],"output_names":["服务"]},"unit":1,"returns":"VRS","orientation":"input","refine":true,"budget":10000}
```

|operation|可选参数（均可指定 budget）|额外必需字段|
|---|---|---|
|benchmark|reference、returns、orientation、refine|无，遍历全部单位|
|radial|reference、returns、orientation、refine|unit|
|additive|reference、returns|unit|
|directional|reference、returns|unit、gx、gy|
|super|returns、orientation|unit|
|scale|无|unit|
|productivity|无|unit、after 快照|

默认 CRS、input、refine=true、reference=data。每种操作拒绝不能履行的字段。JSON 限长262144 code units、深度8、单个数字最长8192字符，拒绝重复键、未知键和未来 schema。unit 从0起，budget 为0..50000整数，默认10000。径向精化两阶段共享预算；批量/跨期/敏感性按每次模型求解适用预算。

错误码为 invalid、infeasible、unbounded、iteration_limit、numerical。respond 将错误转 JSON。benchmark 的顶层成功仍可能含失败行，须检查 summary.failures 和每行 status；成功统计的 mean/minimum/maximum 为 JSON 数值（不是数组）；全部失败时为 null。失败不参与排名，成功按分数降序竞争排名，同分容差 `1e-7*(1+abs(anchor))`，同分保持评估顺序。

## 验证与数值边界

```sh
moon version --all
moon info
moon fmt --check
moon check --deny-warn
moon test --deny-warn
moon build --deny-warn
python tools/audit_source.py
```

对 wasm-gc、wasm、js、native 分别追加 `--target <target>`。CI 在四后端运行检查、测试、构建、三个场景、接口及格式验证。当前测试集覆盖投影、边界、状态及排序，其中32个固定种子独立合成面板、**512个 SciPy/HiGHS 最优值**，比较四种规模技术下的投入、产出、加性和方向模型，容差 `1e-6*(1+abs(expected))`，不比较非唯一权重。

独立重算（建议使用临时副本，生成器会覆盖夹具和生成测试）：Python 3.10+，安装 `python -m pip install scipy==1.14.1` 后先运行 `python tools/test_verify_oracles.py`，将 `tools/oracle-fixtures.json` 复制为 `expected.json`，运行 `python tools/generate_oracles.py`，用 `python tools/verify_oracles.py expected.json tools/oracle-fixtures.json` 核对，再执行 `moon fmt` 和 `moon test`。本地最初生成使用 SciPy1.9.1；CI以1.14.1重算并按1e-7相对/绝对容差比较保存值。Python/SciPy 不是运行时依赖。另有解析算例、尺度/置换不变量、最大维度、冗余约束、预算及格式错误回归。

建模默认把每个正 Double 的最短往返十进制表示单独转为 BigInt 有理数，再精确地按 2 的整数次幂缩放。不再因某个参考行的小数位数多就改变整列精度。先按全部参考行检查数据范围；若某行的投入不少于另一行、产出不多于另一行且至少一项严格较差，则求解时可把它的权重全部转给后者。返回时仍按原顺序列出所有参考行，被剔除行权重为零。相同观测、互有优劣的行不剔除。两阶段单纯形用有理数消元、比较符号和比值，采用 Bland 选择和迭代上限。输入、公开结果和原单位投影仍为 Double，不能恢复被 Double 舍弃的原始位数，也不提供条件数保证。

兼容整列按同一单位相乘的数据。优先用评估表中未被其他单行支配的行识别单位。识别成功后，增删或重排参考行不改变已确定的单位。按从粗到细检查表中实际出现的 `10^-1` 至 `10^-9`：需要至少两个不同的更大整数倍（不超过一百万倍），且至少一个只能通过乘法复现。只有该列全部未被支配的评估读数都能按同一单位相乘复现时，才为整列确定乘法单位。选中单位后，能逐位复现的读数按整数与该单位的精确二进制乘积建模，其余仍按最短往返小数解释。`0.3` 和 `3 * 0.1` 不合并。

分表构造时，评估表可能只有一行。若未确定单位，则用目标行及未被支配的参考行补证：目标值必须能由该单位精确复现，还须有两个相异且不同于目标值的参考读数，满足上述单位、倍数和乘法证据要求。优先选择能复现全部相关读数的单位；仅当不存在完整刻度时才采用首个符合上述条件的混合刻度。若有参考读数不在乘法刻度上，且目标值乘除两种写法一致，则统一使用十进制坐标：整刻度按整数除以十进制倍率建模，其他读数按最短往返小数。若同一刻度的两种相邻写法并存，则把较紧的一侧（投入较高、产出较低）放在刻度上，另一侧保留差别，且不越过相邻读数。没有证据则仍用最短往返小数。`select` 与共同换算保留原表规则，单期池保留原规则，多期池按合并后的表重新识别。换算系数不同的列按可见值识别；CSV、JSON 只保留可见数据。仅凭 Double 无法还原计量来源，需要严格保留换算时请用 `Dataset::rescale`。

径向精化沿用第一阶段最优表，只允许主目标检验数为零的列入基；多重最优时同伴权重不唯一。原约束尺度容差 `1e-7`，径向投影和方向产出按目标归一化的相对容差 `1e-6`；实质违约、非有限目标及预算耗尽仍显式失败。有理数运算增加 CPU/内存开销，尤其是大面板和近退化约束；尺寸和迭代限制不是延迟保证，不宜在无超时隔离的服务中直接处理不可信批量请求。没有性能或统计覆盖率百分比的承诺。

方法和结构见 [architecture.md](docs/architecture.md)，公共接口见 [pkg.generated.mbti](pkg.generated.mbti)，选题比较见 [duplicate-check.md](docs/competition/duplicate-check.md)，验收门禁见 [acceptance.md](docs/competition/acceptance.md)。

## 许可、参考与 AI

[LICENSE](LICENSE) 为 MIT；[NOTICE.md](NOTICE.md) 说明来源；[AI-USE.md](AI-USE.md) 披露 AI 使用。参考 DataEnvelopmentAnalysis.jl（MIT）的数学功能语义，未复制代码、文档或数据，不是全量移植。运行时仅依赖 MoonBit core 标准库。AI 辅助设计、实现、测试和文档；自验不等于赛事组正式验收。

## 历史：0.1.2 修复记录

- 报告成功统计值显式输出 JSON 数值，全部失败仍输出 null，不再泄漏 Option 的数组表示。
- 窗口池化兼容文档允许的最长 Unicode 单位名称，使用有界且唯一的参考标识。
- 强有效性诊断拒绝非有限 factor/松弛值，避免可变结果数组被修改后 NaN 误判。
- 无公共接口签名变化；该历史版本基线为 `moonc 0.10.22+124d61d05`；0.1.3 发布基线及当前开发工具链见上方环境章节。


## 0.1.3 修复记录（2026-12-05）

- 产出径向投影残差使用扩张后的 `phi*y0` 归一化，避免大的合法扩张因子放大浮点舍入误差；投入方向对应使用 `theta*x0`。真正的约束短缺仍不能通过检查。
- 拒绝零/非有限径向因子，以及目标、加权投影和松弛量的非有限算术结果。
- 修复相近最小比值、近重合约束和第二阶段舍入面导致的误判；仅新增 core BigInt 标准库导入，无外部运行时或公共 API 变化。
- 新增解析大扩张、真实短缺、溢出、极小最优解、近重复产出、两活跃产出精炼，以及公开 benchmark 的效率/目标/排名回归。
- 修复自验不代表官方验收通过；需要复现本节历史版本时指定 0.1.3；正常安装使用上方当前版本。外部验收证据和私人材料不放入公开仓库。
