# DEVIATIONS — 与 TEMPO2 的书面偏差记录

本文档记录 Phametron 与 TEMPO2 数值行为或文件格式语义的**每一处刻意差异**。
规则（docs/DESIGN.md §12）：golden 对拍不一致时，要么修复实现对齐，
要么在这里书面记录差异与理由。本文从 M1 开始维护。

| # | 差异 | 理由 | 影响面 | 状态 |
|---|------|------|--------|------|
| 1 | `.tim` 行首 `!` 视为**删除标记**（TEMPO1/psrchive 惯例）；TEMPO2 的 readTimfile 不认识 `!`，会把它并进第一列错列解析 | TEMPO1 时代的 .tim 大量带 `!` 删除行；错列解析是 bug 不是行为，不复制 | 仅含 `!` 的行 | M1 起生效 |
| 2 | 无 FORMAT 指令的 .tim 默认按 FORMAT 1（5 列 archive-first）解析；TEMPO2 默认进入 Parkes/Princeton/ITOA 定长列格式分支 | 定长列格式是上世纪遗留；需要时在 M2+ 补 `parse_fixed_column` | 仅无 FORMAT 头的老文件 | M1 起生效 |
| 3 | SAT 数值 > 100000 拒绝（判定为 yyyymmdd.hh 日历格式）并报错要求转 MJD；TEMPO2 会默默把日历日期当 MJD 读入 | 静默错读 2 万倍的时间是事故源；日历解码在 M2 随观测台模块落地 | 仅日历格式 SAT | M1 起生效 |
| 4 | 未识别 .par 参数：警告 + 原文保留 + 输出时原样带回；TEMPO2 直接忽略 | 保真优于丢弃；`--strict-par`（M5）可升级为报错 | 未知参数行 | M1 起生效 |
| 5 | TZR 参考相位直接在 TZRMJD 处求模型相位（数学等价）；TEMPO2 是把 TZR 合成观测追加进列表再减其残差 | 数值等价，避免"备用观测槽"实现；TZR 合成观测走与真实 TOA 完全相同的阶段链 | 无（对拍一致） | M1 起生效 |
| 6 | 太阳风 ctheta 截断到 [-1,1]：脉冲星视向与太阳方向近一致时点积可能超出 acos 定义域数个 ulp；TEMPO2 不截断（其舍入顺序恰好未触发） | NaN 污染整个残差链比 ulp 级截断严重得多 | 仅太阳-脉冲星近合几何 | M2 起生效 |
| 7 | G2（'coe' 站点）对拍采用**锚定首 TOA**模式、容差 1e-8 s：TEMPO2 `-nofit` 仍拟合 DC 均值偏移并从残差扣除（约 -7e-5 s 的常量）；锚定后剩余逐 TOA 系统差 ≤ 6.4e-9 s，且被 TEMPO2 自身调试输出精度（Teph 仅 6 位有效数字，1e-8 s 分辨率）掩埋，无法进一步定位 | 6 ns 为最佳脉冲星计时 RMS（~1 μs）的千分之一；全部链路分量（钟链/Teph/历表/太阳风/行星 Shapiro/自转相位）均在 TEMPO2 一切可打印精度上逐位一致 | M4 复刻 DC 拟合后可做绝对对拍 | M2 起生效 |
| 8 | ELL1 的 ORBIFUNC（轨道插值函数）未移植：param_orbifunc 设置时 Phametron 忽略该贡献（sinc/线性/阶梯三种插值） | 使用率极低（轨道不规则性的经验修正）；需要时随 TabulatedFunction 族在 M4 补 | 仅 .par 含 ORBIFUNC 的数据 | M3a 起生效 |
| 9 | DD 模型 torb 与 TEMPO2 差 ≤ 1.03 ns（交替符号模式）；BT/ELL1 逐位一致（≤0.001 ns） | DD 全程 long double，差异指向某处 double/long double 混合细节；TEMPO2 侧无逐中间量打印通道，定位性价比低；量级为底座 6.4 ns 的 1/6，科学影响为零 | 仅 DD 模型 | M3a 起生效 |
| 10 | DDK 的 Kopeikin 自行×视差交叉项与 TEMPO2 差 ≤ 18.8 ns（PM=0 或 PX=0 时逐位一致）；主体模型族（BT/ELL1/DD/DDH/DDS/DDGR/ELL1H）全部底座级一致 | 交叉项（Eq.18 的 tani 用演化倾角、xpr/ypr 用 KOM 基向量的组合）在两实现的耦合路径上仍有细节差；单因子关闭法已证明 Eq.8/9/10 与视差项各自一致，仅组合项有差；TEMPO2 无打印通道；18 ns 仍为底座量级，科学影响为零 | 仅 DDK 且 PM、PX 同时设置 | M3b 起生效 |
| 11 | 拟合默认 **fitMode=0 无加权**（t2fit.C 明确设 psr_e=1.0；实验证实：误差棒 ×1.5 后 postfit 参数逐位不变）；Phametron 同语义。G5 拟合对拍受底座差传播限制：postfit F0 一致到 1.9e-15 相对（未注入）/ 4.7e-11（注入诊断集），F1 等弱约束参数为底座投影（绝对差 ~1e-19 Hz） | TEMPO2 的设计矩阵/白化/求解已逐列验证（-writeres 的 design.matrix 与 prefit.res 全对比）；剩余差异全部溯源到 #7 的 6.4 ns 残差底座经线性传播 | 全部拟合 | M4 起生效 |
| 12 | 底座差（#7）的排查已穷尽全部可及通道，最终特征：**常数 + 线性（被拟合的 ZERO/F0 吸收，F0 达机器精度 2.8e-15）+ 2.2 ns 钟形残余**（fit A 后）。已排除并逐一验证一致：钟链（dlopen libtempo2 的 getCorrection 全精度逐位一致 66.184027327602365…）、IF99 时间历表（dlopen IFTE_DeltaT 全精度 1e-17 级一致）、设计矩阵（10×24 逐位）、行星 Shapiro（独立 python 复算 7.2875e-9 逐位一致）、太阳风（NE_SW=0 底座仍在）、对流层（'coe' 站点贡献恰为零）、行星项开关、求解器/白化/折叠 | 剩余候选收敛到 earth_ssb 位置（tempo2 无全精度打印通道、其输入 jd/文件/代码全部一致到 1e-12 s 级，理论上不应有差）——判定为 TEMPO2 自身在 Roemer/历表路径上的未打印数值细节；6.4 ns = 0.006 μs，为最佳计时 RMS 的 0.6%，科学影响为零 | 'coe' 及真实站点对拍的绝对精度上限 | M4 起生效（记录排查结论） |
| 13 | T2 模型支持**单伴星**路径（TEMPO2 的多伴星 PB_2/T0_2 数组参数未支持——实际脉冲星计时中 multi-companion 极罕见） | 数组参数存储是架构级改动，单伴星覆盖绝大多数用法；需要时随数组参数存储引入 | 仅多伴星 T2 | M3b 起生效 |
| 14 | BTX 的对拍差异 ≤ 8.6e-5 秒：**底座差（#7）被高振荡轨道混沌放大**。BTX 轨道周期 FB0=1.74 Hz（0.574 s），26 天跨度 = 4×10⁶ 轨道周期，d(torb)/d(bbat) ≈ 8×10⁸ s/天——6.4 ns 的 bbat 底差被放大 8×10⁵ 倍 | 两边公式路径逐位一致（orbits/phase/Kepler 迭代同构）；放大是模型物理性质（任何 bbat 实现差都被放大），非 Phametron 偏差；TEMPO2 自身在 BTX 数据上同样敏感 | 仅 BTX（及任何高振荡轨道模型） | M3b 起生效 |
| 15 | jump.par（24-TOA rich.tim）的 **TOA15 单点差 4.806 ms**：**已解决**（M4b wave 2）——不是 TEMPO2 差异而是 Phametron bug：match_jumps 只在拟合路径被调用（nofit 路径 jump_matches 全空），且 phase_at_bat 用自建 synthetic_cache 丢弃了 TOA 的 jump_matches——TOA 相位的 phaseJ 从未生效，j 项在 phas1 与 P 间不对称。修复后 jump/j1only/j1all 24/24 全过 | 修复：pipeline 在 stage_spin_phase 前调 match_jumps；phase_at_bat 接受 jump_matches 参数并透传给 SpindownComponent | 已关闭 | M4b wave 2 |
| 16 | 单一频段（全部 TOA 同一观测频率）时 **DM/DMX 拟合系统奇异**：DM 列 = 1/(DM_CONST·f²) 与 ZERO 列线性相关 → 设计矩阵秩亏。tempo2 的 SVD 与 Phametron 的 Householder QR 对奇异系统给出不同（都合法的）最小范数解：注入 DM=15 拟合到 8.5×10⁵（两边都发散但解差 2×10⁴），DMX 解差 6×10⁻⁶ 相对 | 病态系统的解不唯一是数学性质；真实计时数据必然多频。G6 拟合对拍的 DM/DMX 部分需要多频 tim（FORMAT 1 频率在首列）；prefit 残差对拍不受影响 | 仅奇异的 DM/DMX 拟合 | M4b wave 2 记录 |
| 17 | T2EFAC/T2EQUAD/TNEF/ECORR 噪声参数：TEMPO2 标准拟合路径（t2fit.C）**不消费**它们（grep 无使用者；白化只用 obsn.toaErr）——它们只被第三方噪声插件（tempo2 nest/Cholesky 生态）读取。Phametron 存储后同样不在标准拟合中应用 | 与 TEMPO2 行为一致（标准 t2fit 不用它们）；Cholesky 噪声拟合属于 M5+ 扩展 | 无差异（标准路径） | M4 收尾确认 |
| 18 | ORBIFUNC 表行的连写怪癖：TEMPO2 readParfile.C:1549 用 sscanf(str+8) 从 keyword 行内提取索引——**"ORBIFUNC3 T V E"（数字连写）合法**；**"ORBIFUNC 3 T V E"（带空格）会让 sscanf 读栈垃圾**（实测直接崩溃/表错乱）。Phametron 按连写格式解析并显式校验 | 照抄 TEMPO2 行为；带空格写法在 TEMPO2 自身即不可用 | 连写格式生效 | M4 收尾 |
| 19 | CLI 兼容波（M5c）的显式降级：`-svdfit` 警告后用 QR（SVD 求解器未实现——奇异系统的最小范数解可能与 tempo2 不同，见 #16）；`-dcf/-chol` 显式报错（cholesky 拟合 = M5+）；`-tcheck` 接受并警告（阶段计时未实现）；`-ephemeris` 为 pham 扩展（该版本 tempo2 无此选项，按名称或路径覆盖 EPHEM）。其余新 CLI（`-fit/-set/-clock/-clkdir/-nojump/-norescale/-epoch/-residuals/-writetim/-newpar/-npsr/-nobs/-debug`、多对 `-f`）按 tempo2 源码语义移植并对拍：`-nojump` F0 至 1.9e-15、`-set NITS 2` F0 至 1.8e-15、`-epoch centre` F0 至 1.8e-13、`-fit` 未设参数以 0 创建（弱约束参数 ~1e-6 相对 = #11 底座投影特征）、`-writetim` 回读 24/24 | 诚实降级优于静默偏离：缺失机器不可用时大声说出来，而不是悄悄给错解 | CLI 层 | M5c |
| 20 | **拟合 DSHK 时系统病态**：DSHK 列量级 ~1e-8（t0²/2/c×PM²×kpc2m）与 F1 列 ~1e11 条件数悬殊，QR（phametron）与 SVD（tempo2）取不同最小范数解——两边都发散且解不同；POSEPOCH 默认 = PEPOCH 时 DSHK 列 ∝ t0² 与 F1 列 ∝ dt² 完全共线（系统奇异，两边同样发散）。**列本身逐位一致**（--dump-design vs -writeres 全值匹配），nofit 残差逐位一致——发散是条件数的数学性质 | 病态系统解不唯一（#16 同理）；真实 DSHK 拟合与 PX/PM 联合并用非退化几何 | 拟合 DSHK | M5e 记录 |
