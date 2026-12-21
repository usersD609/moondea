# 来源和许可证

MoonDEA 是独立编写的 MoonBit 实现，MIT，版权见 LICENSE。

功能对标为 javierbarbero/DataEnvelopmentAnalysis.jl（https://github.com/javierbarbero/DataEnvelopmentAnalysis.jl ，MIT）。阅读其径向源码与测试以核对数学语义；未复制其代码、文档、测试数据或可版权表达，不声称完整移植或上游认可。未覆盖其权重限制、网络/动态 DEA 等全部能力。

数学基线为 CCR/BCC 包络约束、归一化松弛目标、四距离 Malmquist 分解；公式和取向见 README。

MoonBit core（https://github.com/moonbitlang/core ，Apache-2.0）为工具链标准库，不将其 vendored 入仓库。

## 验证环境与实际分发内容

- [Python](https://docs.python.org/3/license.html) 解释器和标准库（PSF License Agreement 及随附历史、第三方许可）用于开发和验证。`tools/generate_oracles.py` 直接使用 [NumPy](https://github.com/numpy/numpy/blob/main/LICENSE.txt) 与 [SciPy](https://github.com/scipy/scipy/blob/main/LICENSE.txt)（均为 BSD-3-Clause），经 `scipy.optimize.linprog` 调用 [HiGHS](https://github.com/ERGO-Code/HiGHS/blob/master/LICENSE.txt)（MIT）。`tools/verify_oracles.py` 和 `tools/test_verify_oracles.py` 只用 Python 标准库核对面板、模型和目标值，并测试核对规则。
- 随源码提供本项目编写的生成和核对脚本、固定种子 6092026 独立合成的 32 个面板、512 个求解期望值（`tools/oracle-fixtures.json`）及生成的 `oracle_wbtest.mbt`。不含第三方业务数据、上游测试或求解器实现。上述项目文件随本项目按 MIT 提供，工具许可证不因计算数值而自动转移给结果。
- GitHub Actions 仅按固定提交引用 [actions/checkout](https://github.com/actions/checkout/blob/main/LICENSE) 和 [actions/setup-python](https://github.com/actions/setup-python/blob/main/LICENSE)（MIT），不复制其实现。验证环境、Actions 和外部二进制并非本项目的运行依赖或源码包内容；运行依赖只有 MoonBit core。
- 分发本项目源码或其实质部分时保留 `LICENSE` 中的版权、许可和免责条款。若另行打包标准库、第三方源码、解释器或二进制，须按实际组件及版本附带相应版权、许可、免责和适用的 NOTICE、修改声明；本项目的 MIT 不能替代这些义务。
