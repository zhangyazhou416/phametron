# Golden 对拍（tests/golden/）

> 运行 pham 前设 `export PHAMETRON=$PWD/config`（Phametron 的数据树；
> 本文里 `tempo2` 命令与 `$TEMPO2` 仅用于生成本地参考文件）。

基准组与验收矩阵见 docs/PARITY.md §10。G1、G2 已落地：

## G1 — spin（barycentric '@' TOAs，M1 验收）

数据：`g1_spin/minimal.par` + `g1_spin/minimal.tim`
（8 条 '@' TOA，REFPHS TZR，F0/F1/PEPOCH）。

复现（tempo2 在 $TEMPO2/bin/tempo2，runtime 在 $TEMPO2）：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g1_spin/* "$tmp"/ && cd "$tmp"
tempo2 -f minimal.par minimal.tim -residuals -nofit   # -> residuals.dat
phametron/build/debug/apps/pham -f minimal.par minimal.tim --resid pham_res.dat
python3 -I phametron/tests/golden/compare_residuals.py residuals.dat pham_res.dat
```

M1 结果（2026-12-22）：8/8 TOA 与 tempo2 一致到其输出精度（~10 位有效数字），
最差偏差 < 1e-14 s。相位约定与折叠算法逐条复刻自 formResiduals.C，
见 docs/DEVIATIONS.md #5（TZR 平移后不重新折叠——折叠边界逐位一致的关键）。

## G2 — astrometric chain（'coe' 地心站，M2 验收）

数据：`g2_coe/minimal.par` + `g2_coe/minimal.tim`（8 条 'coe' TOA，同脉冲星）。
链路：钟链（coe→UTC→TAI→TT(BIPM2019) 图搜索）→ DE440 历表两遍求值 →
IF99 时间历表（TIMEEPH_short.te405）TT-TDB → Roemer 迭代 + 太阳/行星 Shapiro →
太阳风（NE_SW=4 球面模型）→ formBats 装配 → MEAN 参考残差。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g2_coe/* "$tmp"/ && cd "$tmp"
tempo2 -f minimal.par minimal.tim -residuals -nofit
phametron/build/debug/apps/pham -f minimal.par minimal.tim --resid pham_res.dat
python3 -I phametron/tests/golden/compare_residuals.py residuals.dat pham_res.dat 1e-8
```

M2 结果（2026-12-22）：锚定首 TOA 后 8/8 通过，最差逐 TOA 偏差 6.4e-9 s。
锚定与容差依据见 docs/DEVIATIONS.md #7（tempo2 -nofit 的 DC 均值拟合扣除 +
其调试输出精度极限）。`f0_amplified.par` 是 F0=1 Hz 的放大诊断变体
（残差直接以秒等于 bat 差，用于逐位隔离链路分量）。

`g2_coe` 的分量级验证（tempo2 -debug 可打印量）：
- 钟链总值 66.184027327602365 s（图搜索路径 coe→UTC→TAI→TT(BIPM2019)）
- TT-Teph：0.00149485090054179 / … / 0.00166155382497228（TOA0…7）——与
  tempo2 的 6 位打印全部一致
- Roemer/Shapiro(TOA4)：-499.035941102488 s / 9.27544146194732e-05 s ✓
- 太阳风(TOA4)：1.00854983435658e-05 s（tempo2 tdis2=1.00855e-05）✓

## G4 — binary models（8 个：BT/ELL1/DD/DDH/DDGR/DDK/DDS/ELL1H，M3 验收）

数据：`g4_binary/{bt,ell1,dd,ddh,ddgr,ddk,dds,ell1h}.par` + 共享 `minimal.tim`
（8 条 'coe' TOA，同 G2）。链路在 G2 之上增加：`BinaryModelRegistry` 分发 →
torb（轨道延迟）→ 进入自转相位（deltaT = (bbat−PEPOCH)×86400 + torb，
formResiduals.C 逐位复刻）。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g4_binary/* "$tmp"/ && cd "$tmp"
for m in bt ell1 dd ddh ddgr ddk dds ell1h; do
  tempo2 -f $m.par minimal.tim -residuals -nofit && cp residuals.dat ${m}_ref.dat
  phametron/build/debug/apps/pham -f $m.par minimal.tim --resid pham_${m}.dat
  python3 -I phametron/tests/golden/compare_residuals.py ${m}_ref.dat pham_${m}.dat 1e-8
done
```

M3 结果（2026-12-23，M3b 补齐后共 13 模型）：12/13 锚定对拍通过（底座级
≤ 7.3e-9 s）；torb 一致性的**直接验证**（二元−自转双重差分法，消去折叠影响）：
BT ≤ 0.001 ns、ELL1 ≤ 0.0003 ns、DDH/DDS/DDGR/ELL1H/BTJ/MSS/T2-DD/T2-ELL1H
底座级、DD ≤ 1.03 ns（DEVIATIONS #9）、DDK 交叉项 ≤ 18.8 ns（#10）。
注意 ddgr.par 的 SI 由 mass2dd 从 MTOT/M2 派生（.par 里的 SINI 对 DDGR 无效），
参数须使 x/ar < 1 否则 TEMPO2 自身报 brace<0。

M3b 补充：BTJ ≤ 6.4e-9（跳变项逐位）、MSS ≤ 6.4e-9（SHAPMAX+Wex 项逐位）、
T2-DD ≤ 6.5e-9、T2-ELL1H ≤ 6.4e-9（内嵌 Kopeikin/FW10 一致）、ELL1k ≤ 6.4e-9。
**BTX ≤ 8.6e-5 s**：底座差被高振荡轨道混沌放大（FB0=1.74 Hz → d(torb)/d(bbat)
≈ 8×10⁸ s/天，DEVIATIONS #14）——非实现偏差。

G4b 数据：g4_binary/{btj,btx,ell1k,mss,t2_dd,t2_ell1h}.par（tempo2 侧运行需
-nofit；注意 ELL1k 大小写不敏感匹配）。

## G2b — 黄道坐标（M5f，g2_ecliptic/）

ELONG/ELAT/PMELONG/PMELAT（别名 LAMBDA/BETA/PMLAMBDA/PMBETA）。TEMPO2 的
方案是读入直通（ELONG 度值直接当 RAJ 弧度存）+ 所有太阳系向量 equ2ecl
旋转——一个刚体旋转，几何上等价于把脉冲星方向真转换到赤道系；Phametron
走后者（读入时转换，倾角 84381.4059″），下游保持纯赤道系。混用两系报错；
ELONG/ELAT 须成对（tempo2 的伪系单坐标模式不做）。

数据：`g2_ecliptic/ecl_coe.par`（J0000+0000 位置的反变换 + coe tim）；
参考 `t2_eclc_ref.dat`。

结果（2026-12-24）：nofit 残差 const 0.618 μs + spread 6.45 ns（底座级，
与 G2 赤道坐标完全同级）；'coe' 数据拟合 ELONG/ELAT（→RAJ/DECJ 列）：
F0 rel 1.4e-13，RAJ/DECJ 解与误差逐位一致。注意 '@'（质心）TOA 拟合位置
参数时两边列都退化为 NaN（earth 向量为零）——非真实用法，tempo2 自身
同样如此。

## G2c — `-tempo1` / `EPHVER 2` 仿真模式（M5g，g2_tempo1/）

`-tempo1`（或 par 里 `EPHVER 2`/`TEMPO1`）应用 preProcessSimple.C 的同一组赋值：
TDB 单位制 → tt2tdb.C 的 TDB_UNITS 分支（`correctionTT_TB = Teph`，丢 TCB
漂移项；obsTerm 除 IFTE_K 而非 K²；einsteinRate 不乘 K）+ readEphemeris 的
AU 不乘 IFTE_K；`dilateFreq=0`、`planetShapiro=0`、`correctTroposphere=0`、
`ne_sw=9.961`；`TIMEEPH=FB90`、`T2C=TEMPO`、`UNITS=TDB` 作为配置记录
（FB90/T2C 未实现，见 DEVIATIONS #21）。附 `<algorithm>` 修复：
`ecliptic`/`tt_tdb` 无新隐患。

数据：`g2_tempo1/minimal.par` + `minimal.tim`（同 G2）+ 参考
`t2_tempo1_ref.dat`（tempo2 `-tempo1 -nofit`）。

结果（2026-12-24）：
- G1（'@' 数据，`-tempo1`）：**8/8 逐位一致（4.56e-13，同 G1 底座）**
- G2 'coe'（`-tempo1`）：形状 **spread 5.8 ns**（底座级）；常量 1.54 μs 为
  DEVIATIONS #7 DC 约定差
- 元凶隔离：单独 `UNITS TDB` 贡献 3.2 ms（TT-TB 公式差，被折叠成脉冲周期
  的分数）；单独 `TIMEEPH FB90` ≤ 0.61 ns；单独 `T2C TEMPO` 0 差

## G3 — 多观测台与闰秒边界（M5h，g3_clocks/）

真实台站链落地（get_obsCoord_IAU2000B → SOFA c2t00b + EOP 序列；对流层
tropo.C；观测台位置/速度接入 tt_tdb obsTerm、Roemer/Shapiro、太阳风、
行星 Shapiro、对流层）。数据集：gbt（GBT 钟链 gbt2gps→gps2utc）与 pks
（Parkes 钟链 pks2aus→aus2utc）交替 8 条 TOA，跨 MJD 57754.0 闰秒边界。

数据：`g3_clocks/minimal.par` + `minimal.tim`；参考 `t2_g3_ref.dat`。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g3_clocks/* "$tmp"/ && cd "$tmp"
phametron/build/debug/apps/pham -f minimal.par minimal.tim -n --resid pham.dat
```

M5h 结果（2026-12-24）：**8/8 差 ≤ 4.6e-13 s（打印 0.0000 μs）**；拟合 F0 相对差
1.6e-14、F1 6.1e-10。CTEST 的回归点同时覆盖 gbt/pks 两钟链与闰秒边界。

## G6c — Shklovskii/DSHK（M5e，g6_dshk/）

`stage_shklovskii`（secularMotion.C 逐位移植）：DSHK 设置且任一自行分量设置时，
`shklovskii = t0²/2/c × DSHK×kpc2m × (PMRA²+PMDEC²)×mas_yr2rad_s²`，
`t0 = (bat − POSEPOCH)×86400`（POSEPOCH 默认 PEPOCH），对所有 TOA 无差别生效
（含 '@'——tempo2 的 obsn 循环不区分）；`bbat = bat − shklovskii/86400`。
拟合走 stdPosition 列（t2fit_position.C param_dshk 分支）+ simpleAdd 更新。

数据：`g6_dshk/dshk.par`（G1 minimal + PMRA 10/PMDEC −5/DSHK 0.5）+
`minimal.tim`；参考 `t2_shk_ref.dat`（tempo2 nofit）。

结果（2026-12-24）：nofit 残差 **8/8 逐位一致（0.000e+00）**；设计矩阵
DSHK 列与 tempo2 逐值一致（列序不同：pham 按注册表序）。**拟合 DSHK 时
系统病态**：DSHK 列量级 ~1e-8 与 F1 列 ~1e11 条件数悬殊，QR 与 SVD 取不同
最小范数解（DEVIATIONS #20）——列一致、解发散是数学性质；且 POSEPOCH
默认 = PEPOCH 时 DSHK 列与 F1 列完全共线（系统奇异）。

## G6b — glitch（M5d，g6_glitch/）

`GlitchComponent`（TEMPO2 formResiduals.C phase4 逐位移植）：GLEP_n 门控
（`tp >= tgl`，tp 含 torb）、GLPH/GLF0/GLF1/GLF2 多项式项、GLTD_n×GLF0D_n
指数衰减族（2/3 重指数按 TEMPO2 的 double 截断精度复刻）、GLTD=0 时 GLF0D
项消失的怪癖照搬。拟合列 = t2FitFunc_stdGlitch 逐式移植（GLF2 的
1e9 缩放列 + 1e27 更新因子）；GLEP 在数据跨度外拒绝拟合列（警告文本同
tempo2），`-allglitch` 绕过门控。

数据：`g6_glitch/glitch.par`（G1 minimal + GLEP_1=55270、GLPH_1/GLF0_1 拟合、
GLF1_1/GLTD_1/GLF0D_1 固定）+ `minimal.tim`；参考文件 `t2_glitch_ref.dat`/
`t2_postfit.par` 由 tempo2 生成。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_glitch/* "$tmp"/ && cd "$tmp"
tempo2 -f glitch.par minimal.tim -residuals -outpar t2.par   # 参考已入库
phametron/build/debug/apps/pham -f glitch.par minimal.tim -o pham.par -residuals
```

M5d 结果（2026-12-24）：nofit 残差 **8/8 逐位一致（0.000e+00）**；fit
postfit 残差 **逐位一致**，GLPH_1/GLF1_1/GLTD_1/GLF0D_1/F0 逐位一致，
GLF0_1 相对差 1.4e-13（QR/SVD 舍入级）。单元测试 test_glitch（10 个分组）。

## G6 — jump/dmx/色散（M4b，rich.tim 24 TOA）

M4b 引入 TEMPO2 的 JUMP（条件跳变）、DMX（色散区间步）与 **ISM 色散延迟
tdis1**（此前缺失：DM 参数一旦出现在 par 里，tempo2 的 31.7 ms/DM=15 级
色散延迟立即使残差差 3.3 μs–32 ms——M4b 补上 dm_delays.C:267 的
dmval/DM_CONST/1e-12/freqf² 全链路，含 DMX 区间步）。

M4b 同时修复 **DM 拟合列常量**（M4a 遗留）：t2FitFunc_stdDm 用 legacy
DM_CONST=2.41e-4（tempo2.h:116），此前误用太阳风的 DM_CONST_SI=7.436e6，
列差 3×10¹⁰ 倍 → DM 拟合解发散到 2.6×10¹⁶。

G6 结果（prefit，锚定差）：dmx（DM 15 + DMX 区间）24/24 底座级 ✅；
nojump 24/24 ✅；jump/j1only/j1all 24/24 ✅（TOA15 谜 = Phametron 的
phase_at_bat 丢 jump_matches bug，修复后关闭，DEVIATIONS #15）。

G6 拟合对拍（postfit）：jump.par — F0 一致到 3.1e-15 相对、
JUMP1 = −0.0022969547 一致；dmx.par — 单频 DM/DMX 系统奇异（#16），
prefit 不受影响。

加权拟合（fitMode=1，par 里 MODE 1 / pham -w）：psr_e = toaErr（μs→s），
F0 一致到 3.1e-15 相对（unweighted 的 G5 结果不变，两模式分别对拍）。

多频 DMX 拟合（rich_multifreq.tim，12×1400 + 12×400 MHz）：postfit 残差
24/24 底座级（6.9 ns）；DM/DMX_0001/DMX_0002 解一致到 1.5e-6 相对
（条件数 ~1e8 的底座放大；单频时系统奇异见 #16）。

G5 误差棒（unweighted）：outpar 第 4 列 = update 后 display 误差
（t2UpdateFunc 的 error 语义：F0 原样、Fk xerr/86400^(k+1)/scale×F0）——
F0 误差 2.9579033e-7 vs 2.9579040e-7（2.3e-13 绝对）、F1 误差
1.982790e-13 vs 1.982790e-13（2.3e-19 绝对）✅。

ORBIFUNC（ELL1 轨道相位表，SIFUNC 1 + 20 行 ORBIFUNC<n> 连写表）：
minimal.tim 8/8 底座级 ✅（sinc 插值逐位一致，#18 的连写怪癖）。

数据：/tmp/g4/{jump,dmx,nojump,j1only,j1all,orbifunc}.par + rich.tim +
rich_multifreq.tim。

## G6n — GLS / `-dcf` cholesky 拟合（M5j，g6_noise/）

广义最小二乘：`-dcf covar.dat` 给出协方差函数文件（首字符 = escale 因子【被读入并忽略】，
随后是整数天滞后的 C(τ)，单位 s²）；线性插值成 C_ij（滞后 = |bat−PEPOCH|）、
测量误差（EFAC/EQUAD 膨胀后）入对角、Cholesky 分解白化残差与设计矩阵、
SVD 求解（long double，T2_SVD_TOL=1e-27）。cholesky 路径强制 fitMode=1
（默认按 √chisq 重标，`-norescale` 关闭）并在拟合前把 TOA 序列按 SAT 排序一次
（sortToAs 语义）。`-chol` 是 `-dcf` 的别名（参考实现里同一个变量）。

数据：`g6_noise/`——24 条 '@' TOA（40 天跨度，注入的残差 = 对拟合将用的同一
协方差做 cholesky 采样的实现），`covar.dat`（σ=1.2 μs、τ0=12 d 指数衰减，
41 个滞后）；`gls_efac.par/.tim` 带 `-fe 1400` 旗标与
T2EFAC/T2EQUAD/TNEF/TNEQ/TNGlobalEF/TNGlobalEQ 全家族膨胀。
注：'@' TOA 的 prefit 残差含 MEAN 参考的固有平滑相位趋势（零注入网格同样
出现；两实现逐位一致地看到它），golden 钉的是拟合行为而非实现量级。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_noise/* "$tmp"/ && cd "$tmp"
# 参考已入库（重生成需 tempo2 + $TEMPO2 runtime）：
#   tempo2 -f gls.par gls.tim -dcf covar.dat -outpar t2_gls.par
#   tempo2 -f gls_efac.par gls_efac.tim -dcf covar.dat -outpar t2_gls_efac.par
phametron/build/debug/apps/pham -f gls.par gls.tim -dcf covar.dat -o pham.par
phametron/build/debug/apps/pham -f gls_efac.par gls_efac.tim -dcf covar.dat -o pham_efac.par
phametron/build/debug/apps/pham -f gls.par gls_shuffled.tim -dcf covar.dat -o pham_shuf.par
```

M5j 结果（2026-12-24）：
- **协方差矩阵 576/576 格逐位一致**（vs tempo2 `-debug` 的 chol.covarMatrix，%.28lg）
- base 拟合 **F0 逐位一致**、F1 相对差 7.9e-16；EFAC 全家族变体 F0 逐位、
  F1 1.6e-16；乱序 tim（排序回归）与有序结果逐位一致
- `-norescale` 与 `-set NITS 2`（每轮重读协方差、重分解）分别对拍一致
- out.tim 写 `MODE 1`（fitMode 强制）；residuals.dat 与标准路径同为
  DEVIATIONS #7/#12 的 DC 常量约定（6.192e-7 s 常量 + 1e-12 底座）
- 乱序输入下参考 tempo2 自身段错误（DEVIATIONS #25）；CTEST 回归点
  （tests/unit/test_noise.cpp）同时覆盖 base/EFAC/乱序三组与
  解析/插值/分解/白化/膨胀的单元数学

## G6-N — TempoNest 傅里叶 GP 拟合（M5k，g6_nestlike/）

TNRedAmp+TNRedGam（及 TNDMAmp+TNDMGam）启用傅里叶 GP：2·(TNRedC+TNRedFLog)
条 sin/cos 幅度列（t2FitFunc_nestlike_red 的频率阶梯）+ 每幅度一条高斯先验
约束行（constraints_nestlike_red：rho = A²/12π²·f1yr⁻³·(f·365.25)^(−γ)·df，
含 log 频段差分、corner、第二幂律、QP 项）。约束行以**增广行**进入求解器
（数据行白化、约束行原样附加——TKfit augmented assembly），误差自由度
= 行数 − 参数数。默认 TNsubtractPoly flags=1：**subtractTNPoly** 在每轮拟合后
把红噪实现的多项式投影从 F0/F1（DM 家族从 DM）中扣减（t2fit.C:605-745 逐式
移植）——输出的 F0/F1 是扣减后的值。

数据：`g6_nestlike/`——24 条 '@' TOA（40 天跨度），三变体：
`nestlike.par`（TNRedC=6 线性阶梯）、`nestlike_full.par`（+log 频段/corner/
第二幂律/QP）、`nestlike_dm.par`（+TNDM 家族，检验 DM 列的 κ·freqSSB² 除子
——freqSSB 按观测路径原始单位使用：'@' 为 MHz）。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_nestlike/* "$tmp"/ && cd "$tmp"
# 参考已入库（重生成需 tempo2）：
#   tempo2 -f nestlike.par nestlike.tim -outpar t2_nestlike.par
#   tempo2 -f nestlike_full.par nestlike.tim -outpar t2_nestlike_full.par
#   tempo2 -f nestlike_dm.par nestlike.tim -outpar t2_nestlike_dm.par
phametron/build/debug/apps/pham -f nestlike.par nestlike.tim -o pham.par
```

M5k 结果（2026-12-24）：三变体 **F0 与 tempo2 逐位一致**（rel 0.0），
F1 一致到 1.3e-14 / 1.6e-12 / 2.6e-11 相对（弱约束参数的底座投影，
DEVIATIONS #11 同征）；误差列一致到 9e-15 / 9e-15 / 5e-11。设计矩阵与
constraints.matrix 与 tempo2 `-writeres` 转储逐格一致（360/180 格）。
CTEST 回归点：tests/unit/test_noise.cpp（G6-N 段，三变体）。

**实现注记**：QR/SVD 求解器的增广行界（数据行白化、约束行参与分解、
chisq 只计数据行、dof = 总行数 − 参数数）；第二傅里叶家族的列必须补齐
到先前约束行之后的全行数（对先前约束零耦合）；ECORR 拟合显式报错
（DEVIATIONS #28）。

## G8-polyco — TEMPO1 式 polyco（M5l，g8_polyco/）

`--polyco "MJD1 MJD2 NSPAN NCOEFF MAXHA SITE FREQ"`（`-polyco_file` 作输出前缀）：
按日绕过台站中天布置 Chebyshev 节点假 TOA（atimfake，31 点/组、±5 分钟余量、
1e-8 日截断怪癖），过完整残差管线取模型相位（obsn.phase 的 phaseint 重组 +
phas1 小数扣除，formResiduals.C:2204/2347-2350），每组 60 分钟做 Chebyshev 拟合
转常规多项式系数（tzFit + chebpc + pcshft），写 `polyco_new.dat`（TEMPO1 格式，
下游折叠工具的标准输入）与 `newpolyco.dat`（参考的长格式）。

数据：`g8_polyco/`（G1 的 '@' 纯自转数据 + 参考文件；spec "55264.6 55265.6
60 12 12 @ 1400"）。'@' 不需历表，CTEST 可独立运行。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g8_polyco/* "$tmp"/ && cd "$tmp"
# 参考已入库（重生成需 tempo2）：
#   tempo2 -f minimal.par minimal.tim -polyco "55264.6 55265.6 60 12 12 @ 1400"
phametron/build/debug/apps/pham -f minimal.par minimal.tim \
    --polyco "55264.6 55265.6 60 12 12 @ 1400"
```

M5l 结果（2026-12-24）：`polyco_new.dat` **全部字段逐位一致**（名字/日期/UTC/
TMID/DM/doppler/rms/rphase/F0/site/span/ncoeff/频率/系数）；`newpolyco.dat`
头字段逐位一致，rphase 在 4/48 组差 ~2e-9 周期、系数差至 2.1e-12 绝对
（相位求和顺序的舍入底，DEVIATIONS #29）。'@' 的 doppler -9999.990 为参考
自身单位怪癖。CTEST 回归点：tests/unit/test_polyco.cpp。

**实现注记**：polyco 在拟合前运行（参考引擎的 -polyco 块位于主拟合循环之前
——prefit 模型）；'@' 站假 TOA 全走 barycentric 语义；TZR 参考走其自身站链。

## G7 — `-global` 联合拟合（M5m，g7_global/）

`-global global.par`：全局 par 并入每个脉冲星（readParfileGlobal 语义），
fit flag **2** 的参数为全局列——各模型的派生函数按本模型数据求值，装配为
[全局, 模型 0 局部, 模型 1 局部, ...] 列序的单一增广 SVD（行按模型拼接、
各自 error 白化、约束行原样附加），解按列映射缠回每个模型、经普通更新
函数应用（全局参数值共享）。t2fit.C:356-534 逐式移植。

数据：`g7_global/`——两个 '@' 脉冲星（psr_a/psr_b，各 12 TOA、局部 F1 拟合），
`global.par`（全局 F0，flag 2）。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g7_global/* "$tmp"/ && cd "$tmp"
# 参考已入库（重生成需 tempo2；多脉冲星 outpar 命名 NAME_1/NAME_2）：
#   tempo2 -f psr_a.par psr_a.tim -f psr_b.par psr_b.tim \
#       -global global.par -outpar t2_out.par
phametron/build/debug/apps/pham -f psr_a.par psr_a.tim \
    -f psr_b.par psr_b.tim --global global.par -o out.par
```

M5m 结果（2026-12-24）：全局 F0 两脉冲星**逐位一致**（rel 0.0）；F1 一致到
7.3e-16 / 2.9e-16 相对；F1 误差 10 位一致。CTEST 回归点：
tests/unit/test_global.cpp。

**语义澄清**：JUMP 行的 fit flag 只区分 0/1——flag 2 = 不拟合（参考
readParfile.C:306），不存在全局跳转旗标（DEVIATIONS #30）。

## G6-wave — WAVE fitwaves（M5n，g6_wave/）

fitwaves 正弦展开：`WAVEEPOCH`/`WAVE_OM`(rad/day，flag 1 启用拟合列)/
`WAVE_SIN<n>`/`WAVE_COS<n>`（胶连索引）。相位项
（om·(k+1)·(bbat−WAVEEPOCH)，×F0）入 phase5（WaveComponent）；
拟合列 2·nWhite（偶 cos 奇 sin，Xoff=WAVEEPOCH−PEPOCH，
t2FitFunc_fitwaves）；更新为减法（t2UpdateFunc_fitwaves）。

数据：`g6_wave/`——'@' 12 TOA，注入 1.5sin−2cos(8rad/day)+噪声
（µs 级），WAVE_OM flag 1 + 零幅 WAVE_SIN/COS1-2 拟合两谐波。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_wave/* "$tmp"/ && cd "$tmp"
# 参考已入库（重生成需 tempo2）：
#   tempo2 -f wave.par wave.tim -outpar t2.par -residuals
phametron/build/debug/apps/pham -f wave.par wave.tim -o out.par -residuals
```

M5n 结果（2026-12-24）：postfit 残差 12/12 **逐位一致**（max diff 0）；
F0 逐位一致、F1 3e-15；**WAVE1/WAVE2 幅度（sin+cos）逐位一致**
（d = 0.00e+00）。CTEST 回归点：tests/unit/test_wave.cpp。

## G6-ifunc / G6-dmmodel — IFUNC/DMMODEL 表格族（M5n，g6_ifunc/ + g6_dmmodel/）

**IFUNC**（`SIFUNC <mode>` + `IFUNC<n> <mjd> <val> <err>` 胶连行）：相位插值表。
mode 1 = sinc（speriod = T[1]−T[0]，BBAT 参）、2 = 线性（SAT 参、边钳位）、
0 = 阶梯（最后 T[k]≤SAT 的值）。拟合列 ifuncN 条 = masked basis
（SIFUNC 1 用 sinfunc(BAT)，否则 ifunc(SAT)）；更新 V[k] −= val。
CONSTRAIN AUTO → constraint_ifunc_0 行。

**DMMODEL**（`DMMODEL <v>` 门控 + `_DM/_CM/DMOFF <mjd> <v> <err>` 行）：
色散分支替代 DMX（dmval = DM + ifunc(DM表, SAT)）；拟合列 = dmoffsDMnum 条
DM 列（除子 DM_CONST·(freqSSB/1e6)²）+ dmoffsCMnum 条 CM 列；更新
DM[k] += val、CM[k] = val；CONSTRAIN DMMODEL_MEAN → 均值约束行
（dmoffsDM_weight，默认 1）。

数据：`g6_ifunc/`（'@' 12 TOA + 5 点 sinc 表，注入 sinc 残差）、
`g6_dmmodel/`（'@' 12 TOA + 6 点 _DM 表 + CONSTRAIN DMMODEL_MEAN，
注入线性插值色散）。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_ifunc/* "$tmp"/ && cd "$tmp"
# 参考已入库（重生成需 tempo2）：
#   tempo2 -f ifunc.par ifunc.tim -outpar t2.par
phametron/build/debug/apps/pham -f ifunc.par ifunc.tim -o out.par
```

M5n 结果（2026-12-24）：**IFUNC 表值 5/5 逐位一致**（F0 简并容差 6.6e-14，
sinc 子空间与 F0 线性列近共线）；**DMMODEL F0 逐位一致**、表值刚体平移
6.3e-12 pc/cm³（被 ZERO 列吸收——[表均值, ZERO] 简并族的求解器分裂，
物理等价）。CTEST 回归点：tests/unit/test_table.cpp。

**后续已落地**：CONSTRAIN IFUNC_COV（M5q #36）、TELX 拟合列（M5r #37）、
QUAD_IFUNC（M5z #53）、NE_SW_IFUNC（M5u #40）、侧输出文件（M5z #58）。

## G6-ecorr — ECORR/TNSECORR 逐 epoch jitter（M5o，g6_ecorr/）

数据：`g6_ecorr/ecorr.par`（'@' 最小自转模型 + `MODE 1` + 两条 `TNECORR`
（`-fe L 2.0`、`-fe S 1.0`）+ 一条 `TNSECORR -tel gbt 0.8`）+
`ecorr.tim`（5 个观测 epoch：L×2/epoch、S×1/epoch、gbt×2/epoch，epoch 内
TOA 间隔 <1 s、跨 epoch 按天隔开，`-tobs` 600/1800 秒）。

实现（DEVIATIONS #33）：每个选中的观测 epoch 一个受约束拟合参数——列在组内
TOA 上为 1；约束行权重 `1e6/ecorrval`（TNSECORR 按代表 TOA 的 `-tobs` 做
`/sqrt(tobs/3600)` 缩放，缺失 → 1.0）；更新累加 TNWhiteSignal/TNWhiteErr。
`MODE 1`（par）与 `.tim MODE` 同时补齐 fitMode 语义。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_ecorr/* "$tmp"/ && cd "$tmp"
tempo2 -f ecorr.par ecorr.tim -residuals -outpar t2.par
phametron/build/debug/apps/pham -f ecorr.par ecorr.tim -outpar pham.par -residuals
```

M5o 结果（2026-12-25）：5 个 jitter 组（3 条 TNECORR + 2 条 TNSECORR）列/先验行
数量一致；F0 相对差 <1e-14（`205.93088860151965`）、F1 机器精度、F0/F1 误差
10 位一致；postfit 残差与 `t2_residuals.dat` 逐 TOA 一致。CTEST 回归点：
tests/unit/test_ecorr.cpp（selector/30 s 分组/TNSECORR tobs/重叠报错/MODE 读回）。

注：安装参考二进制（2023.05.1 系）的 jitter 分组是旧算法（相对代表 TOA ±1 s，
不区分 selector）；本 fixture 的 epoch 布局使其与源码树（2026.10.1）的
30 s + selector 新算法分组一致，两套参考结果相同。

后续组随里程碑加入，流程相同。

## G6-constrain — CONSTRAIN PARAM 高斯先验（M5p，g6_constrain/）

数据：`g6_constrain/constrain.par`（'coe' 数据上拟合 F0/F1/RAJ/DECJ/PMRA/PMDEC）
+ 5 条 `CONSTRAIN PARAM`（F0/F1/RAJ/DECJ/PMRA，**target = par 当前值** → RHS=0，
两语义分叉点之外的区域）+ `minimal.tim`（8 条 coe TOA）；参考 `t2c.par`。

实现（DEVIATIONS #34）：每条先验一行增广约束——匹配列权重 factor/err、RHS
sign·(target−current)/err（RAJ 以 h:m:s、DECJ 以 d:m:s 解析并换算 err；
PMRA/PMDEC factor 含 cos(dec)；F_k factor 逐式含 F_k≥10 缺 1e23 的怪癖）。
**参考的 SVD 分支不应用 RHS**（无 LAPACK 构建下先验目标被静默丢弃，退化为
钉住当前值）——pham 按 QR 分支语义应用 RHS；RHS=0 的 fixture 两侧一致。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_constrain/* "$tmp"/ && cd "$tmp"
tempo2 -f constrain.par minimal.tim -outpar t2c.par
phametron/build/debug/apps/pham -f constrain.par minimal.tim -outpar pham.par
```

M5p 结果（2026-12-25）：F0/F1 值逐位一致；F0/F1/PMRA/PMDEC 误差 16 位一致
（RAJ/DECJ 误差按参考的 秒时/角秒 打印换算后一致）；PMDEC（弱数据方向）值
1e-11 相对。RHS 应用由 test_constraint 的解析断言验证（1e-12 紧先验把 F0
拉到 target−1e-15 内）。CTEST 回归点：tests/unit/test_constraint.cpp。

## G6-covmodel — `-dcf` MODEL 脚本 + fitted-IFUNC（M5q，g6_covmodel/）

数据：复用 G6n 的 `gls.par`/`gls.tim`/`covar.dat`（24 '@' TOA，EFAC 膨胀链）。
脚本（协方差描述按首行分发——数字 = 纯 DCF，否则关键字脚本）：

| 文件 | 内容 | 验证点 |
|------|------|--------|
| `model_dcf.dcf` | `PSR J0000+0000` + `DCF covar.dat` | 脚本 DCF ≡ 纯文件（F0 逐位一致） |
| `model_wrongpsr.dcf` | `PSR OTHER` + `DCF covar.dat` | PSR 过滤拒绝 → 零协方差（对拍参考的同一行为，逐位） |
| `outer.dcf` → `inner.dcf` | `INCLUDE` 链 | 递归读入（逐位） |
| `pl.dcf` | `MODEL T2PowerLaw 4.5 1.0e-2 0.2` | FFT 谱→协方差（TK_fft 逐式移植） |
| `matern.dcf` | `MODEL T2Matern1.5 1.0e-3 12.0` | 闭式核（逐位） |
| `ifunc_fit.par`/`ifunc.tim` | g6_ifunc par 但 `SIFUNC 1 1` | SIFUNC 门修复回归：F0/IFUNC 表值/误差与参考逐位一致 |

实现（DEVIATIONS #24 取代记录 / #36）：cholesky_readT2CholModel 全关键字 +
T2calculateCovarFunc 族（两侧功率谱镜像 + TK_fft + (86400·365.25)²·365.25 归一）
+ addCovar 的 9 分支 MJD 窗口 + cov2dm；脚本内相对路径按参考语义相对 CWD。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_covmodel/* "$tmp"/ && cd "$tmp"
tempo2 -f gls.par gls.tim -dcf pl.dcf -outpar t2_pl.par
phametron/build/debug/apps/pham -f gls.par gls.tim -dcf pl.dcf -outpar pham_pl.par
```

M5q 结果（2026-12-25）：脚本 DCF / INCLUDE / wrongpsr / Matern F0 **逐位一致**；
T2PowerLaw F0 相对差 <1e-14、误差 10 位一致（F1 相对 5e-10 = QR/SVD 弱方向舍入底）；
fitted-IFUNC（SIFUNC 1 1）F0 逐位一致、表值与误差逐位一致。CONSTRAIN IFUNC_COV
无可对拍 golden（参考约束函数读行外元素，#36）——单元测试以白噪声协方差的解析
Cholesky 逐元素验证约束行装配。CTEST 回归点：tests/unit/test_covmodel.cpp。

## G6-tnfam / G6-tel — TempoNest 噪声族 + TEL 拟合（M5r）

数据：`g6_tnfam/`（g6_nestlike 的 24 '@' TOA 三组）：`band.par`（双 TNBandNoise）、
`group.par`+`nestlike_flags.tim`（双 TNGroupNoise）、`chrom.par`+`coe.tim`
（TNChrom*，freqSSB^Idx 分数）、`swgp.par`+`coe.tim`（`NE_SW 4.0 1` 拟合 +
SWGPAmp/Gam/C 球面太阳风基）——四组 F0 均与参考逐位一致（误差 10 位）。

`g6_tel/`：`tel.par`（`STEL_DX 1 1` + 三行 `TEL_DX<n>` 表 + `CONSTRAIN TEL_DX`）+
`minimal.tim` → `t2.par`：TEL_DX 列与参考 design 矩阵数值一致；约束行
(T[k]−PEPOCH)^order×1e15；F0 1e-12、误差 1e-5 内一致（未约束组合线性基与
F0/F1 近共线，#16 类）。TELX 列（Maclaurin，STL_FBAT 门控）在 test_tel 中解析验证。
CTEST 回归点：tests/unit/test_tnfam.cpp、tests/unit/test_tel.cpp。

## G6-m5u — 小模型补全（M5u，g6_m5u/）

数据（coe 数据 `coe.par`/`coe.tim`；dmmodel 数据 `dmmodel.tim`）：

| 文件 | 内容 | 验证 |
|------|------|------|
| `pmrv.par` | `PMRA 10 / PMDEC -5 / PMRV 1e9 1` | PMRV 残差项+拟合列；F0/误差逐位一致（PMRV 常规量级贡献 ~1e-17 s 被 double roemer ulp 吞掉，参考亦然，故用大值） |
| `nesw.par` | `NE_SW_IFUNC 1 1` + 3 行 `_NE_SW` | 风速表残差/列/更新；F0/误差逐位一致、表值 1e-8 相对 |
| `fb.par` | `TIMEEPH FB90` | FB90 时间历表（TDB.1950.2050）；残差形状一致（差 #7 DC 常量） |
| `dx.par` | `dmmodel.par` 的 `CONSTRAIN DMMODEL_MEAN` → `DMMODEL_X` | mean+cw_0 行；F0 逐位一致、误差一致 |

实现见 DEVIATIONS #40。CLI `-reminder/-name/-allParTim` 冒烟验证（无 golden 文件）。
CTEST 回归点：tests/unit/test_extras.cpp。

## G5 — fitting（M4 验收）

数据：`g5_fit/fit_f0f1.par`（F0/F1 拟合，BT 固定轨道）+ `g5_fit/injected.tim`
（24 条 'coe' TOA，SAT 已平移注入 −100 μs 残差）。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g5_fit/* "$tmp"/ && cd "$tmp"
tempo2 -f fit_f0f1.par injected.tim -outpar t2_post.par -residuals
phametron/build/debug/apps/pham -f fit_f0f1.par injected.tim -o pham_post.par --resid pham_res.dat
python3 -c "
def rd(p):
    out={}
    for line in open(p):
        parts=line.split()
        if len(parts)>=2 and not line.startswith('#'):
            try: out[parts[0]]=float(parts[1])
            except ValueError: pass
    return out
t2=rd('t2_post.par'); ph=rd('pham_post.par')
for k in ('F0','F1'):
    print(k, 'rel diff =', abs(ph[k]-t2[k])/abs(t2[k]))"
```

M4 结果（2026-12-23）：
- **F0 相对差 1.9e-15**（机器精度）——拟合约定逐项复刻的证明
- F1 相对差 1.7e-6，绝对差 2.5e-19 Hz——tempo2 自身 SVD(double) 的数值误差
  （Phametron 的 long-double QR 更精确），非 Phametron 偏差
- 验证过的拟合约定：fitMode=0 **无加权**（实验：误差棒 ×1.5 postfit 逐位不变，
  DEVIATIONS #11）、ZERO 常数列恒在且不回写参数、F0 乘法更新 / Fk 以 F0 为参考
  的缩放更新、设计矩阵 x = bbat−PEPOCH（天）
- **设计矩阵逐位一致**（BIT-IDENTICAL）：`--dump-design` 导出 vs tempo2
  `-writeres` 的 design.matrix，10 列 × 24 行全等：

```bash
python3 -I phametron/tests/golden/compare_design.py t2_design.matrix pham_design.matrix \
  "ZERO,F0,F1,PB,T0,A1,OM,ECC,OMDOT,GAMMA" "ZERO,A1,ECC,F0,F1,GAMMA,OM,OMDOT,PB,T0"
```

（列序：tempo2 按参数 enum 序——OM 在 ECC 前；Phametron 按参数 map 字典序。）

后续组（G6 noise、G7 global…）随里程碑加入，流程相同。

## G6-gw — 引力波模型族（M5t，g6_gw/）

数据：`g6_gw/*.par`（G1 自转 fixture + GW 段）+ `minimal.tim`，参考残差
`ref_*.dat`（tempo2 -nofit -residuals）。变体：`gwm`（GWM_A1/A2 双幅响应矩阵）、
`gwm1`（GWM_AMP 单幅 + PHI/DPHASE）、`gwm_ra`/`gwcs_ra`（非零 RAJ/DECJ 位置，
覆盖响应矩阵一般几何——并验证 RAJ/DECJ 60 进制解析修复）、`gwcs`（宇宙弦分段
宽度）、`gwb`（高斯暴）、`gws`/`gws2`（GW_SINGLE 含脉冲星距离项）、`cgw`
（CGW 圆轨道双星）。

实现（DEVIATIONS #39）：各 phaseW GW 块逐式移植（响应矩阵 e^+/e^x、
2(1−cosΘ) 归一与零守卫、单幅 GWM 的 d/a/m 矢量几何、GWCS 分段多项式、GWB
高斯包络、CW 脉冲星项及 CGW 的 omega_prime/h0_prime）；par 关键字特判
（双值位置/APLUS/ACROSS、A1/A2 元素索引、fit 旗标）。

M5t 结果（2026-12-25）：9 个变体残差与参考逐位一致（10 位打印底）。未做：
GWECC（显式报错）、GW 拟合列（拟合 GW 参数显式报错）。CTEST 回归点：
tests/unit/test_gw.cpp。

## G8-pred — 2D Chebyshev 预测器（M5s，g8_pred/）

数据：`g8_pred/minimal.par` + `minimal.tim`（G1 自转 fixture，'@' 站，
TZRMJD/TZRFRQ/TZRSITE 已设）。生成：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g8_pred/minimal.par tests/data/golden/g8_pred/minimal.tim "$tmp"/ && cd "$tmp"
tempo2 -f minimal.par minimal.tim -pred "@ 55264 55290 400 800 11 9 86400"   # -> t2pred.dat（参考入库 t2pred_ref.dat）
phametron/build/debug/apps/pham -f minimal.par minimal.tim -pred "@ 55264 55290 400 800 11 9 86400"
```

实现（DEVIATIONS #38）：ChebyModel/ChebyModelSet 构造（节点 cos(π(i+½)/n)、
4/(nx·ny) 正交变换、Clenshaw 求值、时间导数块、nx/2 双频色散常数拟合、每段
10% 重叠、奇数 NCOEFF 自动进偶）、t2pred.dat 写出格式（%.34Lg / %.25Lg、
每 3 系数换行）、自检网格（每段 5×NCOEFF 点）；`-pred` 写出后直接返回不拟合。

M5s 结果（2026-12-25）：RMS/MAV 打印逐字符一致（1.22e-10 / 3.37e-10 s）；
29 段系数在段尺度下相对差 <1e-17（参考 %.25Lg 打印底之下）；@ 站色散常数
相对差 <1e-12；coe 站同构对拍差 1e-9~3e-8（相位求和舍入底，系数差同量级
2e-20 段尺度）。CTEST 回归点：tests/unit/test_predictor.cpp。

## G8 — 输出文件逐值对拍（M5c 起落地）

**residuals.dat（`-residuals`）**：pham `--residuals` 写出与 tempo2 逐列一致的
三列文件（`%.10g %.10g %.10g` = bat−PEPOCH、residual、err×1e−6，含删除行）。
2026-12-24 验证（g5_fit 数据）：列 0（bat−PEPOCH）与列 2（误差）**逐字节相同**；
列 1（residual）为常量 0.62 μs + 底座 7 ns —— 常量即 DEVIATIONS #7 的 DC 约定差
（tempo2 把 offset 只进报告不改残差输出，#7/#12 已穷尽排查），对拍按
compare_residuals.py 的锚定模式进行。`-nofit` 与拟合两种路径分别验证。

**out.tim（`-writetim`）**：FORMAT 1 + MODE 1（加权时）、删除行 `C` 前缀、
writeTim 五列布局。回读验证：pham 写 → tempo2 读 → 残差与原链一致
（24/24，底座级）。

**新 CLI 对拍（M5c，详 DEVIATIONS #19）**：`-nojump` F0 1.9e-15、
`-set NITS 2` F0 1.8e-15、`-epoch centre` PEPOCH/F0 一致（1.8e-13）、
`-fit` 未设参数以 0 创建并拟合（弱约束 ~1e-6 = #11 底座投影）、
多对 `-f` 逐对处理、`-npsr/-nobs` 接受忽略。

## G6-m5v — M5v 补全批次（g6_gw/、g6_tel/、g6_m5u/）

新增/更新的 golden 与 CTEST 回归点：

- **GWECC**（`g6_gw/gwecc*.par` + `ref_gwecc*.dat`，test_gw）：coalescing PSRTERM 0
  逐位一致；PSRTERM 1/2 与非并合 V 去常量形状一致（TZR 合成观测延续状态未建模，
  DEVIATIONS #41(f)）。GW 拟合列设计矩阵与参考 `-writeres` 数值一致（gwmfit2/
  gwcsfit2/gwsfit2），拟合解因与 F0/F1 共线可能发散（#41(b)）。
- **STL/STL_FBAT 卫星链**（`g6_tel/stl_fbat.*`、`stl_earth.*` + `ref_*.dat`，test_tel）：
  与参考逐位一致（TELX/TELY/TELZ 与速度项、-telx/-tely/-telz 旗标含负数、TEL_DX/DY
  表在 get_obsCoord 与 readEphemeris 的双重语义、STL_FBAT SSB 参考与 vobs、TZR）。
- **DMMODEL_PX**（`g6_m5u/px.par`、`px.tim`、`t2_px_constraints.matrix`、
  `t2_px_param.labels`，test_extras）：约束矩阵与参数标签对拍；**M5y** 起 `-svdfit`
  拟合值（F0/F1、误差、DM/CM 表值+误差）与 `t2_px.par` 逐位一致（参考 SVD 的
  TKsign_d/TKretMax_d double 截断 + double 白化/chisq 复刻，DEVIATIONS #44(a)）。
- **TNShapelet**（`g6_m5u/shp.par`、`t2_shp.par`、`t2_shp.dat`，test_extras）：
  postfit 残差逐位一致，F0/误差/系数一致（系数打印位 1e-5）。
- **TEMPO T2C**（`g6_m5u/t2c_tempo.par` + `t2_t2c.dat`，test_extras）：coe 残差逐位一致
  （lmst/岁差章动/ut1red，TZRFRQ 修复）。
- **多伴星 T2**（test_binary）：解析/回写与单伴星引擎组合验证（外伴星 Doppler 平移来自
  2026.10.1 源码；安装二进制无此平移，故无二进制 golden，#41(g)）。
- **-select PROCESS/LOGIC**（test_toa_selection）、**-writeres**（test_fit）、负数旗标
  解析（test_timfile）。

## G4-T2 — T2 拟合与模型补全（M5w，g4_binary/）

- 拟合 golden：`t2fit_dd.*`（DD：PB/A1/ECC/OM 拟合，`t2fit.tim` 24 TOA）、
  `t2fit_ell1h.*`（ELL1H：PB/TASC/A1/EPS1/EPS2/H3/H4）、`t2fit_kopeikin.*`
  （KOM/KIN 拟合，PMRA/PMDEC/PX）；各附参考 `design.matrix`/`param.labels`/`t2_out.par`。
  设计矩阵按 (param 标签, counter) 逐格对拍一致（%lg 打印精度），更新后参数与参考
  一致到求解器舍入底（rel ≤1e-15）。
- 残差 golden：`t2_kopeikin.par`（KOM/KIN/PMRA/PMDEC/PX/SINI）、`t2_bpj.par`
  （BPJEP/BPJPH/BPJA1/BPJEC/BPJOM/BPJPB 跳跃）、`t2_gr.par`（MTOT calcGR）、
  `t2_daop.par`（D_AOP 数值）；与参考 `-nofit -residuals` 逐位一致。
- 多伴星 T2 导数无二进制 golden（2023 参考二进制无 outer_delay/inner_derivative_dT0
  语义，见 DEVIATIONS #42(e)），由 `test_binary` 有限差分验证。

## G4-ORBIFUNC — ELL1 ORBIFUNC 门控与插值模式（M5x，g4_binary/）

`ell1_orbifunc_{sinc,linear,sinc_override,step,ungated}.par` + `ref_*.dat`（与
参考 `-nofit -residuals` 逐位一致）：
- `sinc`：`SIFUNC 1` + ORBIFUNC 表 → sinc（bbat、周期 T[1]-T[0]，long double）；
- `linear`：无 SIFUNC + `SORBIFUNC 2` → 线性插值（SAT 参、ifunc 边钳）；
- `sinc_override`：`SIFUNC 1` + `SORBIFUNC 2` → 参考中 param_ifunc.val[0]==1 的
  sinc 分支优先（SORBIFUNC 被忽略）；
- `step`：`SORBIFUNC 0` + IFUNC 表 → 阶梯（首个 sat>=T[k]，上限 ifuncN-1 quirk）；
- `ungated`：仅 ORBIFUNC 表、无 SORBIFUNC → 修正关闭（门控 param_orbifunc）。

## G4-T2PTA — T2-PTA 模型（M5y，g4_binary/）

- 残差 golden：`t2_pta.par` + `ref_t2_pta.dat`（24 TOA；迭代 bbat 偏移、DD computeU、
  Shapiro KIN+M2、Kopeikin Eq.73/74 含 PX DAOP、EDOT/PBDOT/A1DOT/OMDOT）——与参考
  `-nofit -residuals` 逐位一致。
- 拟合 golden：`t2fit_pta.par`（F0/F1/PB/A1/OM/ECC/KOM/KIN 拟合）+ `t2fit_pta_design.matrix`
  / `t2fit_pta_param.labels` / `t2fit_pta_out.par`：设计矩阵按 (param 标签, counter) 逐格
  对拍一致，pre/postfit 残差打印一致；拟合值强参数 rel≤1e-10（F1/KIN 方向 9×9 近奇异，
  Δ≤1e-5）。EDOT 无导数（零列），全 15 参数拟合会让参考与 pham 迭代求根死循环——
  pham 加迭代上界抛 ConvergenceError（DEVIATIONS #44(c)）。

## G6-FD — 频率相关延迟族（M5z，g6_fd/）

FDDC/FDDI、FD1..FD9、FDJUMP 全族（DEVIATIONS #45）：

- **fd.par + fd.tim**（4 频率 1400/2000/3000/4000 MHz 循环,'@' TOA——3 频率下
  {ZERO,FD1,FD2,FDDC} 恰好秩亏 1,参考 SVD 解爆炸;4 频率方可解。FD 拟合与 ZERO
  的真实共线在 4 频率下仍使相关达 0.99997,弱方向容差放宽,设计矩阵是精确判据）：
  F0/F1/FD1/FD2/FDDC 联合拟合。参考产物 `t2_fd_{design.matrix,param.labels,par,res.dat}`。
  对拍：nofit 残差 ≤4.6e-13 s；设计矩阵/labels 按 (param 标签, counter) 逐格一致；
  F0/F1 拟合值 rel ≤1e-13,FD1/FD2/FDDC 弱方向 rel ≤1e-9。
- **fdjump.par + fdjump.tim**（双频率,交替 -sys L-wide/L-low 旗标）：FDJUMP1
  （-flag 条件,拟合）+ FDJUMP2（MJD 区间,不拟合）；`t2_fdjump_*` 四件。对拍：残差
  ≤4.0e-13 s、设计矩阵逐位、FDJUMP1 拟合值 14 位一致、outpar 的 FDJUMP1/FDJUMP2/
  FDJUMP_SCALE 行与参考文本一致。
- **fdjumpdm.par**：FDJUMPDM（DM 跳,idx=-2,freqSSB/1e6)^-2/DM_CONST 因子）；残差
  ≤4.7e-13 s。
- 单元测试 test_fd：解析变体（PINT FD<n>JUMP、FDJUMPLOG、FDJUMP_SCALE、FD10+ 警告
  忽略）、解析式相位（freqSSB>1 门、'@' MHz quirk、log/线性/DM 尺度）、-nofit 清
  fdjump 拟合旗标。

复现（tempo2 在 $TEMPO2/bin/tempo2,runtime 在 $TEMPO2）：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_fd/* "$tmp"/ && cd "$tmp"
tempo2 -f fd.par fd.tim -writeres -outpar t2_fd.par          # design/labels/outpar
tempo2 -f fd.par fd.tim -nofit -residuals && mv residuals.dat t2_fd_res.dat
tempo2 -f fdjump.par fdjump.tim -writeres -outpar t2_fdjump.par
tempo2 -f fdjump.par fdjump.tim -nofit -residuals && mv residuals.dat t2_fdjump_res.dat
tempo2 -f fdjumpdm.par fdjump.tim -nofit -residuals && mv residuals.dat t2_fdjumpdm_res.dat
ctest --preset debug -R fd_golden
```

## G6-DMSIN — DM 年调制（M5z，g6_dmsin/）

`DM_S1YR`/`DM_C1YR`（DEVIATIONS #46）：`dmsin.par`（'coe' 站，DM=15、DM_S1YR=1e-3、
DM_C1YR=-5e-4 与 F0/F1 联合拟合）+ `dmsin.tim`（4 频率 1400/2000/3000/4000 MHz 循环、
两年跨度——年相位走满两周期；短跨度下 sin/cos 列与 DM 列近共线，病态无意义）。
随附参考 `t2_dmsin_{design.matrix,param.labels,par,res.dat}`。

对拍：nofit 残差 ≤7.7e-13 s；设计矩阵/labels 逐格一致（%lg 打印精度）；拟合值
DM rel 1e-15、DM_S1YR/DM_C1YR rel ≤7e-14、F0/误差一致；POSEPOCH/DMEPOCH 回显与
参考一致（readParfile.C:2479-2492 的 copyParam 物化）。

复现：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_dmsin/* "$tmp"/ && cd "$tmp"
tempo2 -f dmsin.par dmsin.tim -writeres -outpar t2_dmsin.par
tempo2 -f dmsin.par dmsin.tim -nofit -residuals && mv residuals.dat t2_dmsin_res.dat
ctest --preset debug -R dmsin_golden
```

## G6-SMALL — 小模型批（M5z，g6_small/）

PHASE 相位跳变 / SOLARN0 别名 / NO_SS_SHAPIRO / STEL_CLK_OFFS 时钟偏移表
（DEVIATIONS #47）。'@' 8-TOA tim（`pj.tim`，PHASE 与 CLK_OFFS）+ 'coe' tim
（`small.tim`，太阳风与 Shapiro）：

- `pj.par`：`PHASE 1 55270.5` + `PHASE -1 55278.5`（双跳，正负方向，锚定与
  TZR 自身跳变抵消路径）；参考 `t2_pj_res.dat` + `t2_pj.par`（outpar 的
  `PHASE %+d <锚 SAT+1 s>` 行文本对拍）。残差 ≤4.7e-13 s。
- `sn.par`：`SOLARN0 7.5`（NE_SW 别名，'coe' 太阳风路径）。≤3.5e-13 s。
- `ns.par`：`NO_SS_SHAPIRO`（太阳+行星 Shapiro 全关，参考侧影响 ~39 μs）。
  ≤4.1e-13 s。
- `co.par`：`STEL_CLK_OFFS 1` 门 + 3 行 `TEL_CLK_OFFS<n>` 表（相位项）。
  ≤1.5e-13 s。注意 `STEL_CLK_OFFS<n>` 表行拼写会让参考引擎自身段错误
  （sscanf 偏移 quirk，#47）——fixture 用可用的 TEL_CLK_OFFS<n> 拼写。

复现：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_small/* "$tmp"/ && cd "$tmp"
tempo2 -f pj.par pj.tim -nofit -residuals && mv residuals.dat t2_pj_res.dat
tempo2 -f sn.par small.tim -nofit -residuals && mv residuals.dat t2_sn_res.dat
tempo2 -f ns.par small.tim -nofit -residuals && mv residuals.dat t2_ns_res.dat
tempo2 -f co.par pj.tim -nofit -residuals && mv residuals.dat t2_co_res.dat
tempo2 -f pj.par pj.tim -outpar t2_pj.par
ctest --preset debug -R smallmodels_golden
```

## G4-FIT — 二元模型导数与拟合（M5z，g4_fit/）

八个二元模型（BTJ/BTX/ELL1k/MSS/DDH/ELL1H/DDGR/DDK）的导数 + 更新分支
（DEVIATIONS #48）：`t2fit_<model>.par`（g4_binary 残差 par 的副本，F0/F1 加
模型子集拟合旗标）+ 共享 `g4_binary/minimal.tim`（8 条 'coe' TOA）。每模型
随附参考 `t2fit_<model>_{design.matrix,param.labels,out.par}`（tempo2
`-writeres -outpar`）。

- 设计矩阵按 (param 标签, counter) 逐格一致（%lg 打印精度）：BTJ 7 列、
  BTX 7 列、ELL1k 6 列、MSS 6 列、DDH 7 列、ELL1H 6 列、DDGR 5 列、DDK 7 列。
- 拟合值 QR-vs-SVD 舍入底：BTJ/ELL1k/DDH/ELL1H/DDGR/DDK 1e-12~1e-16；
  BTX（混沌放大，DEVIATIONS #14 同类）1e-4~1e-2；MSS 世俗项 1e-4~1e-6。

复现：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g4_fit/*.par tests/data/golden/g4_binary/minimal.tim "$tmp"/ && cd "$tmp"
for m in btj btx ell1k mss ddh ell1h ddgr ddk; do
  tempo2 -f t2fit_$m.par minimal.tim -writeres -outpar t2fit_${m}_out.par
  cp design.matrix t2fit_${m}_design.matrix; cp param.labels t2fit_${m}_param.labels
done
ctest --preset debug -R binaryfit_golden
```

## G6-IFUNCCON — IFUNC 约束族与 CONSTRAIN AUTO 的 IFUNC 行（M5z，g6_ifunccon/）

`CONSTRAIN IFUNC` / `IFUNC_ONLYF0F1` / `IFUNC_ONLYPHI0` / `IFUNC_NOF0F1` /
`IFUNC_XZERO` 与 `CONSTRAIN AUTO`（DEVIATIONS #49）：`t2fit_ifunc_<variant>.par`
（`g6_covmodel/ifunc_fit.par` 的副本——`SIFUNC 1 1` 表拟合——加一行约束）+ 共享
`ifunc.tim`（12 条 '@' TOA）。每变体参考 `t2_ifunc_<variant>_{design.matrix,
constraints.matrix,param.labels,out.par}`（tempo2 `-writeres -outpar`）。

- 设计矩阵 / param.labels / constraints.matrix 按 (param 标签, counter) 逐值一致
  （%lg 打印精度）；约束行数 9/3/1/7/1/3（IFUNC/ONLYF0F1/ONLYPHI0/NOF0F1/XZERO/AUTO）。
- 拟合值用 SVD（参考无 LAPACK 走 SVD 分支）：IFUNC/NOF0F1/ONLYPHI0/XZERO 逐位；
  ONLYF0F1/AUTO（3 条 Poly 约束）F1 rel ≤1.5e-5、表值 abs ≤1.1e-7（EFACTOR=1e15
  病态舍入底，#44(a) 同类）。

复现：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_ifunccon/* "$tmp"/ && cd "$tmp"
for n in IFUNC ONLYF0F1 ONLYPHI0 NOF0F1 XZERO AUTO; do
  tempo2 -f t2fit_ifunc_${n}.par ifunc.tim -writeres -outpar t2_ifunc_${n}_out.par
  mv design.matrix t2_ifunc_${n}_design.matrix
  mv constraints.matrix t2_ifunc_${n}_constraints.matrix
  mv param.labels t2_ifunc_${n}_param.labels
done
ctest --preset debug -R ifunccon_golden
```

## G6-LINKS — 参数链接（M5z，g6_links/）

`DSHK PX` / `SINI KIN` / `KIN STIG` / `DMMODEL DM`（DEVIATIONS #50）：每个链接一个
par + 共享 tim（`coe.tim` = g2_coe minimal.tim 或 `bin.tim` = g4_binary minimal.tim），
附参考 `ref_<case>.dat`（tempo2 `-nofit -residuals`）。

- `coe_px.par`（PX 2.0 + DSHK PX）：DSHK = 1/PX，残差 ≤4.9e-13 s；
- `dd_sinikin.par`（SINI KIN + KIN 60.0）：SINI = sin(60°)，残差 ≤1e-8 s（DD 底座 #9）；
- `ddk_kinstig.par`（KIN STIG + STIG 0.7）：KIN = asin(2ζ/(1+ζ²))，残差 ≤1e-11 s；
- `dmmodel_dm.par`（DMMODEL DM 1 + DM 15 + 6 行 _DM）：残差 ≤1e-11 s。

复现：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_links/* "$tmp"/ && cd "$tmp"
for c in coe_px dd_sinikin ddk_kinstig dmmodel_dm; do
  t=bin.tim; case $c in coe_px|dmmodel_dm) t=coe.tim;; esac
  tempo2 -f $c.par $t -nofit -residuals && mv residuals.dat ref_${c}.dat
done
ctest --preset debug -R links_golden
```

## G6-DMDERIV — DM 导数系列（M5z，g6_dmderiv/）

`DM1..DM9` Taylor 项与 `DM_SERIES`（DEVIATIONS #50）：`dmtaylor.par`（DM 15 +
DM1 1e-5 + DM2 1e-8 + DM3 1e-11）、`dmpoly.par`（+ DM_SERIES POLY）、
`dmtfit.par`（DM1/DM2 拟合旗标 1）；`coefreq.tim`（4 频率 'coe'）。参考
`ref_dmtaylor_res.dat` / `ref_dmpoly_res.dat` / `ref_dmtfit_{design.matrix,
param.labels,out.par}`。

- 残差：TAYLOR/POLY 均 ≤4.5e-13 s；
- 设计矩阵 + param.labels（param_dm 1 / param_dm 2）逐值一致；
- 拟合（SVD）：DM1/DM2 rel ≤2e-11、F0 逐位、F1 弱方向 2.8e-8；
  DM_SERIES 回显（TAYLOR/POLY）与 DM1..DM9 行回写。

复现：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_dmderiv/* "$tmp"/ && cd "$tmp"
tempo2 -f dmtaylor.par coefreq.tim -nofit -residuals && mv residuals.dat ref_dmtaylor_res.dat
tempo2 -f dmpoly.par coefreq.tim -nofit -residuals && mv residuals.dat ref_dmpoly_res.dat
tempo2 -f dmtfit.par coefreq.tim -writeres -outpar ref_dmtfit_out.par
ctest --preset debug -R dmderiv_golden
```

## G6-PLANETS — 行星质量反作用（M5z，g6_planets/）

`DMASSPLANET<k>`（DEVIATIONS #52）：`dmassplanet.par`（DMASSPLANET5 = Jupiter
质量偏移 1e-3 Msun + 3 频率 'coe' TOA `coe.tim`）残差参考
`ref_dmassplanet_res.dat`；`dmassplanet_fit.par`（DMASSPLANET5 拟合旗标 1）
参考 `ref_dmassplanet_{design.matrix,param.labels,out.par}`（`-writeres`
生成）。

- 残差：earth_ssb 位置/速度反作用后 ≤1e-11 s；
- 设计矩阵 / param.labels：DMASSPLANET5 列（param_dmassplanet 4）逐值
  rel <1e-5（参考 `%lg` 打印精度）；
- outpar：DMASSPLANET5 / F0 / F1 拟合值与参考一致。

复现：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_planets/* "$tmp"/ && cd "$tmp"
tempo2 -f dmassplanet.par coe.tim -nofit -residuals && mv residuals.dat ref_dmassplanet_res.dat
tempo2 -f dmassplanet_fit.par coe.tim -writeres -outpar ref_dmassplanet_out.par
ctest --preset debug -R miscpars_golden
```

## G6-ROBUST — 稳健拟合 ROBUST H/B/W（M5z，g6_robust/）

`ROBUST H` / `B` / `W`（TKrobust.C 移植，DEVIATIONS #52）：`robust.par`
（F0/F1 拟合旗标 1，BINARY BT）+ `robust.tim`（24 个 fake TOA）；参考三
模式的 `-outpar`：`ref_robust_{H,B,W}_out.par`（带 `ROBUST <m>` 行追加）。

- F0/F1 拟合值 rel ≤1.4e-16、误差列 rel ≤1e-14（含参考的误差 quirk：
  e 取最后一次 Huber 循环迭代的 cvm）；
- 注意参考 `-norescale` 只对 fitMode==1 生效（fitMode 0 恒重标）。

复现：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_robust/* "$tmp"/ && cd "$tmp"
for m in H B W; do cp robust.par rr_$m.par && printf 'ROBUST %s\n' $m >> rr_$m.par; done
tempo2 -f rr_H.par robust.tim -outpar ref_robust_H_out.par
tempo2 -f rr_B.par robust.tim -outpar ref_robust_B_out.par
tempo2 -f rr_W.par robust.tim -outpar ref_robust_W_out.par
ctest --preset debug -R miscpars_golden
```

## G6-QUAD — 二次方插值族 QUAD 极向函数与 QIFUNC（M5z，g6_quad/）

`QUAD_OM/POS/EPOCH/QUAD<n>` 与 `SQIFUNC_p/c` + `QIFUNC_p<n>/QIFUNC_c<n>` +
`QIFUNC_POS_p/c`（DEVIATIONS #53）。数据：`quad.tim`（12 TOA 'coe' 四频率）、
par 变体与参考输出：

- 残差（`tempo2 -nofit -residuals`）：`quad.par`（QUAD 极向 nQuad=2）、
  `qif_p.par`（QIFUNC_p mode 1）、`qif_p2.par`（mode 2，含参考的缓存/
  双重累加 quirk）、`qif_m3.par`（mode 3）、`qif_c.par`/`qif_c2.par`
  （QIFUNC_c mode 1/2）；参考 `ref_*_res.dat`，pham 双 pass 残差逐值一致
  （10 位打印底）。
- 拟合：`qif_pc_fit.par`（QIFUNC_p+c 拟合 + `CONSTRAIN QIFUNC_p/QIFUNC_c`）、
  `qif_auto.par`（+ `CONSTRAIN AUTO`）；参考 `ref_<tag>_{design.matrix,
  constraints.matrix,param.labels,out.par,aplus_t2.dat,across_t2.dat}`。
  设计矩阵/约束矩阵/labels/outpar/aplus 表逐位一致。
- `quadfit.par`（QUAD_OM 拟合旗标 1）：参考二进制因自身 paramIndex 未填
  assert 崩溃（#53），`ref_quadfit_cols.txt` 为直接调用参考
  `t2FitFunc_quad_om` 的输出（8 列 × 12 TOA，rel ≤3.4e-12）。

复现：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_quad/* "$tmp"/ && cd "$tmp"
tempo2 -f quad.par quad.tim -nofit -residuals && mv residuals.dat ref_quad_res.dat
# qif_p/qif_p2/qif_m3/qif_c/qif_c2 同理
tempo2 -f qif_pc_fit.par quad.tim -writeres -outpar ref_qif_pc_fit_out.par
tempo2 -f qif_auto.par quad.tim -writeres -outpar ref_qif_auto_out.par
ctest --preset debug -R quad_golden
```

## G7-GLOBAL 扩展 — 全局拟合 + IFUNC / DMMODEL / QIFUNC / CONSTRAIN（M5z，g7_global/）

在原有 F0 全局 golden 基础上增加（DEVIATIONS #53）：

- `global_ifunc.par`（`SIFUNC 2 2` + IFUNC 表 + `CONSTRAIN IFUNC`）与
  `global_ifunc_auto.par`（+ `CONSTRAIN AUTO`）：gate 为全局列的 IFUNC
  拟合；`t2_ifunc[_auto]_out.par_{1,2}` 逐位一致（AUTO 仅首脉冲星得
  IFUNC 行）。
- `global_dm.par` + `psr_dm_a/b.par` + `coefreq.tim`（多频 TOA）：
  全局 DMMODEL + AUTO；`t2_dm_out.par_{1,2}`（含 `_DM` 表值与误差）一致。
- `global_qifunc.par`（`SQIFUNC_p 1 2` + `CONSTRAIN QIFUNC_p` +
  `CONSTRAINT_EFACTOR 1`）：`t2_qifunc_out.par_{1,2}` 与
  `t2_qifunc_aplus_t2.dat`（表值/误差）一致。
- `global_param_f0.par`（`CONSTRAIN PARAM F0`，RHS=0）：约束行耦合全局
  F0 列；`t2_param_f0_out.par_{1,2}` 一致（非零 RHS 归 #34 QR 语义）。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g7_global/* "$tmp"/ && cd "$tmp"
tempo2 -f psr_a.par psr_a.tim -f psr_b.par psr_b.tim \
    -global global_ifunc.par -writeres -outpar t2_out.par
# 其余 global_*.par 同理（dm 用 coefreq.tim）
ctest --preset debug -R global_fit_golden
```

## G6-CM — CM/CM1..CM9 与 CHROMX 频率幂律项（M5z，g6_cm/）

`TNChromIdx` 频率幂律下的色散对应项（DEVIATIONS #54）：`cm_res.par`（CM 1e-4 +
CM1 2e-6 + CM2 1e-7 + CHROMX_1 3e-5 + CHROMXR1/2_1 55300/55700，均 flag 0）
残差参考 `ref_cm_res.dat`；`cm_fit.par`（F0/F1/CM/CM1/CHROMX_1 拟合）参考
`ref_cm_fit_{design.matrix,param.labels,out.par}`。

- 残差：逐值一致（max diff 0.0）；
- 拟合：设计矩阵按 (label,counter) 匹配逐值一致（列序为字母序）；拟合值
  F0/F1/CM/CM1/CHROMX_0001 与误差 rel ≤1e-11/1e-9；outpar 回写一致。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_cm/* "$tmp"/ && cd "$tmp"
tempo2 -f cm_res.par cm.tim -nofit -residuals && mv residuals.dat ref_cm_res.dat
tempo2 -f cm_fit.par cm.tim -writeres -outpar ref_cm_fit_out.par
ctest --preset debug -R miscpars_golden
```

## G6-EVENTS — BRAKE / EXPEVENT / GAUSSEVENT / IPERHARM / TRACK / -radd/-padd（M5z，g6_events/）

12 个 `@` TOA（`events.tim`）与多份 par 变体（DEVIATIONS #55）：

- `brake.par`、`exp.par`、`gaus.par`、`iper.par`、`mix.par`（组合）与
  `ref_*_res.dat`（`-nofit -residuals`）；
- `radd.par` + `radd.tim`（TOA `-radd 1.0` / `-padd 0.25`）；
- `track_base.par`（REFPHS MEAN）、`track_pos.par`（TRACK 100）、
  `track_grad.par`（TRACK -1）、`track_pn.par` + `pn.tim`（TRACK -2 +
  `-pn/-pnadd`）；
- `fit.par`：F0 + BRAKE + EXPEP/EXPPH/EXPTAU/EXPINDEX + GAUSEP/GAUSAMP/
  GAUSSIG/GAUSINDEX 联合拟合，`ref_fit_param.labels`（`param_brake`、
  `param_expep` … `param_gausindex`）与 `ref_fit_design.matrix`（`%lg`
  打印，按标签相对比较 1e-5）；`ref_fit_out.par` 存档。

结果：残差逐值一致（max diff 0）；设计矩阵按 (label,counter) 匹配一致。
CTEST 回归点：tests/unit/test_events.cpp（events_golden）。

## G6-PREPROC — 预处理/配置关键字补全（M5z，g6_preproc/）

DEVIATIONS #56：`clocks.par/tim`（g3 台站数据）与 `events.tim`（@ TOA）上的
TOFFSET/-to/FJUMP/CLK_CORR_CHAIN/EPHEM_FILE/TEMPO1/P-Pdot/ecliptic PM 残差
golden (`ref_*_res.dat`)，`fju.par` 拟合后的 `ref_fju_res.dat` +
`ref_fju_out.par`（JUMP/FDJUMP 回写），`rna.par`（RNAMP/RNIDX/
TNChromSubPolyOrd，`coe.tim`）拟合 `ref_rna_out.par`。

- TOFFSET 别名 `1`→gbt、旗标/频率/MJD 判定；`-to 1.5`；FJUMP 的
  zero-scale JUMP 与拟合 FDJUMP0；CLK_CORR_CHAIN 自定义 gbt→BIPM2019
  链（与默认链残差一致）及错序链报错；EPHEM_FILE 绝对路径与 EPHEM 一致；
  TEMPO1 预设与 @ 残差；P/Pdot 转换；ecliptic 二阶 PM 转换（修正旧
  cos(dec) 双除 bug；单二阶一处 3e-10 s 打印舍入）。
- NITS/RNAMP/RNIDX/TNChromSubPolyOrd/DTHETA/BP/BPP/TSPAN/NSPAN 解析断言。
CTEST 回归点：tests/unit/test_preproc.cpp（preproc_golden）；FJUMP 另见
tests/unit/test_events.cpp。参考命令：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_preproc/* "$tmp"/ && cd "$tmp"
tempo2 -f toff2.par clocks_flag.tim -nofit -residuals
pham -f toff2.par clocks_flag.tim --nofit -residuals
ctest --preset debug -R preproc_golden
```

## G6-TIM — `.tim` 指令/传统格式/JBO 与 out.tim 回写（M5z，g6_tim/）

DEVIATIONS #57：`base.par`（@ events 自转模型）配合：

- `directives.tim`（EFAC/EQUAD/INFO/TIME/SIGMA/EFLOOR/EMAX/EMIN/FMAX/FMIN/
  SKIP/NOSKIP/PHASE/PROFILE_DIR/ESET/END）→ `ref_directives_res.dat` +
  `ref_directives_out.tim`；
- `include_main.tim` + `include_inner.tim` → `ref_include_res.dat`；
- `phase.tim`（`.tim PHASE -1`）→ `ref_phase_res.dat`；
- `jump.par` + `jump.tim`（`.tim JUMP` 与 par JUMP 交互）→
  `ref_jump_res.dat`；
- `parkes.tim` / `princeton.tim` / `itoa.tim` / `tpo.tim`（无 FORMAT 的
  定长列与 HEAD/TOAS 格式，站点 `@`）→ `ref_*_res.dat`；
- `jbo.tim`（type1 台站 + type2 BAT 记录 + 终止记录，二进制）→
  `ref_jbo_res.dat`（-jbo）。

全部残差与参考逐值一致（≤1e-10）；directives out.tim 与参考 writeTim
逐字节一致。CTEST 回归点：tests/unit/test_timfile.cpp（解析断言）与
tests/unit/test_tim_golden.cpp（tim_golden）。

## G6-OUTPUTS — 侧输出文件与诊断（M5z，g6_outputs/）

DEVIATIONS #58：textOutput 的旁路文件与 `-writeres`/`-debug` 诊断：

- `ref_ifunc_static.dat`（g6_ifunc/ifunc.par 静态表，权 1.000）/
  `ref_ifunc_fit.dat`（g6_ifunccon/t2fit_ifunc_IFUNC.par 拟合后，权 0.200 +
  拟合 V/E）；
- `ref_px_dm.dat` / `ref_px_cm.dat`（g6_m5u/px.par 拟合后，权 0.5000）；
- `ref_clockOffset.dat`（g6_small/co.par）、`ref_telescopeXYZ.dat`
  （g6_tel/stl_earth.par）；
- `ref_qifunc_global_covar.cvm` / `ref_qifunc_aplus_across.cvm`
  （g7_global/global_qifunc.par 双脉冲星全局拟合：8 列 solve-order 相关矩阵 +
  `# jj indexParam indexCounter label GLOBAL|<pulsar>`；QIFUNC_p 9 对协方差 +
  `# globalNfit = 8`，仅 p==0 写）；
- TempoNest meta：`nestlike_dm_fit.par`（DM 拟合变体）与
  `ref_nestlike_*` / `ref_chrom_*` / `ref_swgp.meta`；
  `chrom_cm_zero.par`（TNChromC 0 + CM 拟合，验证 TNChrom
  subtractTNPoly(CM) 分支与 outE ×1e6 参考微秒白化 quirk）→
  `ref_chrom_cm_zero_tnredcm_subtract.meta`；
- `ref_qif_pc_fit_cvm.matrix`（g6_quad/qif_pc_fit.par `-debug` SVD 归一化
  协方差下三角，逐行 abs ≤1e-5）。

全部旁路文件与参考文本逐字节一致；全局相关矩阵非零项 rel ≤1e-5（参考 `%g`
6 位打印底）、~1e-15 近零项绝对差 ≤5e-15。`adesign.matrix` / `awhite.res`
按 TKfit QR 加速分支语义写出（安装参考二进制无 LAPACK 的 SVD 分支不产生，
单测按增广系统内容断言）。CTEST 回归点：tests/unit/test_outputs.cpp
（outputs_golden）与 tests/unit/test_fit.cpp（诊断格式）。参考命令：

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g6_tnfam/chrom.par \
    tests/data/golden/g6_tnfam/coe.tim "$tmp"/ && cd "$tmp"
tempo2 -f chrom.par coe.tim -writeres   # tnred*.meta
ctest --preset debug -R outputs_golden
```

## G6-PLUGINS — 移植的 TEMPO2 输出插件（M5z，g6_plugins/）

DEVIATIONS #63：`general2`（覆盖 93 个 token 与 `FORMAT`/`TAB`/`SUB1` 等命令）
与 `exportres` 内置插件，参考输出由 TEMPO2 构建树（匹配的 libtempo2 + `.t2`
插件）生成：

- `ref_general2_minimal.txt`：g1_spin/minimal（@ 自转）上的
  `{sat}|{bat}|{post}|{pre}|{err}|{freq}|{file}|{pulseN0}|{pulseN}|{npulse}|{x}`；
- `ref_general2_clocks.txt`：g3_clocks/minimal（gbt/pks 真实台站）上的
  `{sat}|{bat}|{post}|{clock0}|{clock2}|{clock4}|{clkchain}|{clk_corrA}|{tt2tb}|{ut1}|{earth_ssb1}|{sun_earth1}|{shapiro}|{roemer}|{freqSSB}|{solarangle}|{solar-theta}|{x}`；
- `ref_general2_noise.txt`：g6_tnfam/chrom.par + coe.tim 拟合后的
  `{posttn}|{tnrn}|{tnrnerr}|{tnchrom}|{tnchromerr}|{tndm}|{tndmerr}|{tnswgp}|{tnswgperr}|{tnwhite}|{tnwhiteerr}`；
- `ref_exportres_minimal.res`：g1_spin/minimal 的 `out.res`。
- `ref_matrix_coe_result1.txt` / `ref_matrix_coe_result2.txt` /
  `ref_matrix_coe_result3.txt` / `ref_matrix_coe_nofit.txt`：g2_coe/minimal 的
  matrix 相关矩阵（result 1/2/3、默认 tol、-param F0）及 `-nofit` DC 拟合；
- `ref_matrix_global.txt`：g7_global 双脉冲星 `-global` 拟合的 matrix 输出
  （pham 通过 batch_index/count 输出首尾空行，逐字节比较）；
- `ref_add_pulseNumber_withpn.tim`：g1_spin/minimal 的 `withpn.tim`（格式与
  reference 逐字节一致）；
- `ref_storeTNDM_tndm_offset.txt` / `ref_storeTNDM_tndm.tim`：
  g6_nestlike/nestlike_dm.par + nestlike.tim 的 storeTNDM 输出。

- `ref_flagOutliers_clocks_sigma30.tim` / `ref_flagOutliers_clocks_refit.tim` /
  `ref_flagOutliers_spin_refit.tim`：g3_clocks/g1_spin 上 flagOutliers
  （sigma=30，`-prefitMaxDeleteFrac` 0.1/0.5，含临时删除+重拟合路径）的标记 TIM
  （逐字节一致）；
- `ref_autoDM_nestlike_dt20.grid` / `ref_autoDM_nestlike_dt40m2.grid`：
  g6_nestlike 上 autoDM 的 `DMMODEL/DMOFF/CONSTRAINT_EFACTOR/CONSTRAIN` 行
  （dt20 默认 mode 1、dt40 mode 2；参考 par 其余字段由参考 writer 排布，按行比对）；
- `ref_averageData_clocks_stride.tim` / `ref_averageData_clocks_autoblock.tim` /
  `ref_averageData_clocks_blockinterval.tim` / `ref_averageData_clocks_fitf0.tim`：
  g3_clocks 上 averageData（完整逐 stride 移植）的 `avpts.tim`；配套
  `ref_averageData_clocks_short.tim` / `ref_averageData_clocks_stride0.res` 为逐
  字节诊断 golden，`ref_averageData_clocks_stride0.diag` 按行数/末列容差比对；
  SAT 容差 abs≤1e-9 天、误差 rel≤1e-5（DEVIATIONS #66）；
- `ref_fixData_clocks_table.txt` / `ref_fixData_clocks_fixData.tim`：g3_clocks
  带 `-f L/S` flag 的 fixData plot 1 表/T2EFAC 输出与 `fixData.tim`（逐字节）；
- `ref_angle_three.txt`：三脉冲星 `-gr angle` 的 `angles` 文件（逐字节）；
- `ref_stridefit2_spin.out`：g1_spin `-gr stridefit2 -start 55264 -end 55291
  -dt 10 -width 10 -param F0 -param F1` 的 `stridefit.out`（字段容差，F0 逐位）；
- `ref_dm_clocks_dmvals.dat`：g3_clocks minimal par（追加 `DM 15.0 1`）与两频率
  tim（1400/800 MHz 交替）上的 `-gr dm` `dmvals.dat`（DM 值/误差/索引一致，含参考
  `readTimfile` 不清 nobs 的 TOA 累加 quirk）；
- `ref_simulDM_clocks.txt`：g3_clocks 四对同时 10cm/50cm TOA fixture 的
  `-gr simulDM` stdout（逐字符一致）；
- 图形插件 `plotMany`/`plk`/`quickplot`/`splk` 测试生成 PostScript 文件并检查
  `%!PS` 头与大小，覆盖 `-gr` 参考式参数透传、`plotMany -overlay`、轴码、
  `.res` 输出（`-outres`/`-reswrite`），以及 plk/quickplot/splk 交互键脚本
  `-keys`、`-record/-replay` 回放、参数/拟合旗标编辑宿主回调与 splk `.res`
  写出；无逐值图形 golden（DEVIATIONS #67/#71）。

数值逐字段按相对 1e-8 / 绝对 1e-12 容差比对；文本字段（clkchain 等）精确匹配。
CTEST 回归点：tests/python/test_cli_plugins.py（cli_plugins，29 用例）与
tests/unit/test_plugin.cpp（plugin_runtime）。
