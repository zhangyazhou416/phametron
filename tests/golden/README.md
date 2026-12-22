# Golden 对拍（tests/golden/）

基准组与验收矩阵见 docs/PARITY.md §10。G1（纯自转）已落地：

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

后续组（G2 clock/astrometry、G3 binary…）随里程碑加入，流程相同。
