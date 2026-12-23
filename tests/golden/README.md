# Golden 对拍（tests/golden/）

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

## G4 — binary models（BT / ELL1 / DD，M3a 验收）

数据：`g4_binary/{bt,ell1,dd}.par` + 共享 `minimal.tim`（8 条 'coe' TOA，同 G2）。
链路在 G2 之上增加：`BinaryModelRegistry` 分发 → torb（轨道延迟）→
进入自转相位（deltaT = (bbat−PEPOCH)×86400 + torb，formResiduals.C 逐位复刻）。

```bash
tmp=$(mktemp -d) && cp tests/data/golden/g4_binary/* "$tmp"/ && cd "$tmp"
for m in bt ell1 dd; do
  tempo2 -f $m.par minimal.tim -residuals -nofit && cp residuals.dat ${m}_ref.dat
  phametron/build/debug/apps/pham -f $m.par minimal.tim --resid pham_${m}.dat
  python3 -I phametron/tests/golden/compare_residuals.py ${m}_ref.dat pham_${m}.dat 1e-8
done
```

M3a 结果（2026-12-23）：三模型锚定对拍全部通过（worst 7.3e-9 s ≤ 1e-8，与 G2 底座同源）。
torb 一致性的**直接验证**（二元−自转双重差分法，消去折叠影响）：
BT 差 ≤ 0.001 ns、ELL1 ≤ 0.0003 ns（逐位一致）；DD ≤ 1.03 ns（DEVIATIONS #10）。

后续组（G5 fit、G6 noise…）随里程碑加入，流程相同。
