# moonbit-spectrum 项目申报书

## 基本信息
- 项目名称：moonbit-spectrum：纯 MoonBit 谱估计与超分辨频谱分析基础库（`MieMie1231/spectrum@0.1.2`）
- 参赛者：MieMie1231（https://github.com/MieMie1231）
- GitHub 仓库链接：https://github.com/MieMie1231/moonbit-spectrum（19 个有效 commits，`moonc >= 1.0.0-rc3` CI 全绿）
- 项目方向：MoonBit 科学计算基础库 / 信号处理基础设施
- 是否为移植项目：是（洁净室移植 `cokelaer/spectrum` 与 `astropy.timeseries.LombScargle`）

## 项目简介
`moonbit-spectrum` 面向需要处理非均匀采样、短记录或阻尼衰减时序数据的 MoonBit 开发者，提供零第三方运行时依赖的纯 MoonBit 谱估计基础库。覆盖 Lomb-Scargle 周期图与 Baluev 显著性检验、Thomson DPSS 多锥度谱与谐波 F 检验、Burg/Yule-Walker/修正协方差 AR 谱及 MUSIC/TLS-ESPRIT/Prony 超分辨，支持 `js`、`wasm-gc`、`native` 三后端。

## 通用性说明
- **可复用核心原语**：提供 `SignalDataset`、`LombResult`、`DpssResult`、`ArModel`、`PronyResult`、`AuditCertificate` 等通用原语，可被天文测光、振动模态测试、生物电/HRV、IoT 丢包监测及浏览器 Wasm-GC 可视化工具复用。
- **生态查重与相邻包区分**：截至 2026-12-29 检索 `mooncakes.io`（5,021 个包）与 GitHub `language:MoonBit`，未检出 Lomb-Scargle、DPSS 多锥度、Burg/YW/ModCov AR 或 MUSIC/ESPRIT/Prony 库；相邻包 `moonbitstack/moondsp@0.1.7`（均匀 FIR/IIR/STFT/MFCC/CQT）与 `HK-SHAO/dsp@0.2.0`（均匀 FFT/STFT/Griffin-Lim）聚焦均匀滤波与音频时频变换，与本项目明确互补。

## 预期使用场景
1. **浏览器 Wasm-GC 离线频谱工具**：前端开发者编译为 `wasm-gc`，本地解析含缺口 CSV（支持 UTF-8/UTF-16 BOM 与 `s`/`ms`/`day` 单位），输出 Lomb-Scargle 周期图、Baluev 1%/0.1% 阈值线与 SVG。
2. **CLI 批处理与 CI 门禁**：工程师通过 `tools/spectrum.cjs`（`--stdin`、16 MiB 上限、`--out --exclusive` 及 `0`/`2`/`3` 退出码）自动运行 `burg`、`prony`、`audit` 与 `diff` 单位不变性核验，阻断损坏数据。
3. **下游 MoonBit 应用依赖库**：后端与边缘开发者通过 `moon add MieMie1231/spectrum` 引入（见 `examples/public_consumer`），调用 `multitaper_psd`、`thomson_f_test`、`esprit_frequencies` 构建谐波告警与阻尼模态识别服务。

## 核心功能范围
- 失败关闭字节解码与 CSV 解析 `parse_signal_bytes`/`parse_signal_csv`，支持 UTF-8/UTF-16 BOM、`# TIME_UNIT: s|ms|day` 与 `# FS:` 校验；
- `lomb_scargle.mbt`：标准与浮动均值 `lomb_scargle`、`dy` 权重、4 种归一化、正弦重构与 Baluev (2008) 虚警概率/阈值；
- `multitaper.mbt`：Slepian 三对角精确 `dpss`、均匀/特征值/Thomson 自适应 `multitaper_psd` 与闭式 `thomson_f_test`；
- `ar_spectral.mbt`：`ar_burg`、`ar_yule_walker`、`ar_modcov`、`select_ar_order`（AIC/AICc/BIC/FPE）、极点稳定性与解析 `ar_psd`；
- `subspace.mbt`：`music_spectrum`、`esprit_frequencies`（TLS-ESPRIT 无网格超分辨）、MDL/AIC 维数估计与 `prony_decompose`；
- 独立审计 `audit_lomb`/`audit_dpss`/`audit_multitaper`/`audit_ar`/`audit_subspace`（含 7 组 P0-5 篡改负控）、离线 SVG/HTML5、4 个 `cmd/*` 程序及 13 子命令 CLI；
- 独立 NumPy/SciPy 校验 `verification/verify_oracle.py`（DPSS `9.85e-16`、LS `2.09e-15`、ESPRIT `1.60e-14 Hz`）及双上游严格对照 `verification/verify_astropy.py --strict`（`astropy` 浮动/固定均值 × 4 种归一化与 `cokelaer/spectrum` `arburg`/`aryule`/`modcovar`/`dpss` 全通）；
- 73 个 MoonBit 测试（含 6 个 `README.mbt.md` 文档测试）在 `moonc >= 1.0.0-rc3` 下三后端 debug + `--release` 全通（438/438）、40 项 CLI 契约与 9 项打包变异体拒绝；详表见 `VALIDATION.md` 与 `SOURCES.md`；
- 规范外非目标边界：不含 C/Fortran FFI（FFTW/LAPACK/CUDA）、二维图像谱、桌面交互绘图及均匀网格 FIR/IIR/STFT/MFCC 滤波。

## 移植或参考说明
- 原项目：`spectrum`（https://github.com/cokelaer/spectrum）与 `astropy.timeseries.LombScargle`（https://github.com/astropy/astropy）
- 原许可证：BSD-3-Clause；本项目许可证：Apache-2.0（逐字节 OSI 原文，归属保留于 `NOTICE`）

与原项目相比的简化和重新设计：
- 采用 MoonBit 1.0 `moon.mod`/`moon.pkg` 与 `Result[T, SpectrumError]`，零 NumPy/SciPy/C/Fortran 依赖；
- 纯 MoonBit 实现 Sturm 三对角、Jacobi 特征值/SVD、Householder QR 与 Francis QR（三后端漂移 `1.78e-15`）；
- 剥离 `matplotlib` 桌面绘图，改为离线 SVG/HTML5、严格字节解码、单位不变性 diff 与审计证书；
- 以 MoonBit API、JSON 与 `tools/spectrum.cjs` CLI 交付，已正式发布至 `mooncakes.io`（https://mooncakes.io/docs/MieMie1231/spectrum ，`MieMie1231/spectrum@0.1.2`）。
