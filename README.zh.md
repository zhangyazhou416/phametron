<div align="center">

# PHAMETRON

**phase + metron**(希腊语"度量")—— *度量脉冲相位*。

现代 C++17 脉冲星计时引擎：残差计算与计时模型拟合，所有数值以 TEMPO2 为
golden 基准逐一对拍验证。

[English](README.md) · 中文

</div>

---

## 为什么是 PHAMETRON

| | |
|---|---|
| 🔬 **科学基准学 TEMPO2** | 同输入 → 同输出，golden 对拍验证：质心 TOA 残差逐位一致，拟合解达机器精度（F0 相对差 1.9e-15），输出文件逐列一致。 |
| 🧩 **代码结构学 PINT** | 组件化计时模型、自描述参数注册表、单 TOA 全链路追踪（`--trace`）——代码即文档。 |

## 构建

依赖：CMake ≥ 3.18、C++17 编译器、运行时数据目录（源码树内 `config/`：钟文件、
历表、观测台表、EOP 等）。PHAMETRON 通过 `$PHAMETRON` 定位它：

```bash
export PHAMETRON=$PWD/config        # 构建树内运行
cmake --preset debug && cmake --build --preset debug -j
ctest --preset debug          # 全部单元 + golden + 插件 + Python 测试
```

Presets：`debug` / `release` / `asan`（ASan+UBSan）。第三方库全部源码入树
（离线——不联网拉取、不依赖系统安装）：spdlog · CLI11 · jpleph（与 TEMPO2
逐字相同）· SOFA · PGPLOT（C11 重写版，来自
[astronomy-software-hub/pgplot](https://github.com/astronomy-software-hub/pgplot)）。

## 安装

```bash
# release 构建 + 用户级安装（免 root）：
cmake --preset release
cmake --build --preset release -j
cmake --install build/release --prefix ~/.local    # 去掉 --prefix 则装到 /usr/local

# 系统级安装：
cmake --preset release && cmake --build --preset release -j
sudo cmake --install build/release

# 按组件安装（可选）：
cmake --install build/release --prefix ~/.local --component runtime   # 只要 bin/pham
cmake --install build/release --prefix ~/.local --component dev       # 只要头文件
```

安装内容（GNUInstallDirs 布局）：

| 组件 | 文件 |
|------|------|
| `runtime` | `<prefix>/bin/pham` —— 命令行程序 · `<prefix>/config/` —— 运行时数据目录 |
| `dev` | `<prefix>/include/phametron/` —— 库头文件 |

安装时同时把数据目录位置写入你的 shell 启动文件，按 `$SHELL` 自动选择：

| Shell | 启动文件 | 写入内容 |
|-------|----------|----------|
| `zsh` | `~/.zshrc` | `export PHAMETRON="<prefix>/config"` |
| `bash` | `~/.bashrc` | `export PHAMETRON="<prefix>/config"` |
| `fish` | `~/.config/fish/config.fish` | `set -gx PHAMETRON "<prefix>/config"` |
| 其他 | `~/.profile` | `export PHAMETRON="<prefix>/config"` |

写入内容包在 `# >>> PHAMETRON >>> … # <<< PHAMETRON <<<` 标记块里，重复安装会
替换该块（换 prefix 时更新而非重复追加）。设 `PHAMETRON_SKIP_SHELL_ENV=1`
可跳过；`DESTDIR` 打包安装自动跳过。

新开终端（或 `source` 该文件）后冒烟测试：

```bash
pham -v && pham -f pulsar.par observations.tim -n
```

## 用法

也提供 Python 绑定（`import phametron`，C ABI + ctypes，见
[docs/PYTHON.md](docs/PYTHON.md)）：

```python
import phametron
s = phametron.load_session("pulsar.par", "observations.tim")
s.compute_residuals()
print(s.residuals().rms_us)
s.fit()
s.write_par("postfit.par")
```


```bash
# TEMPO2 兼容核心：
pham -f pulsar.par observations.tim              # 读入、拟合、报告
pham -f pulsar.par observations.tim -n           # -nofit：仅 prefit 残差
pham -f pulsar.par observations.tim -o new.par   # -outpar：post-fit par + 误差

# 诊断工具：
pham -f pulsar.par observations.tim --trace 4                        # 单 TOA 全链路
pham -f pulsar.par observations.tim --log-level "clock:debug,fit:info"
pham -f pulsar.par observations.tim -n --plot /tmp/r.ps/cps --plot-kind time

# TEMPO2 兼容选项波（docs/PARITY.md §9）：
pham -f p.par t.tim -fit F1 -fit DM                 # 参数加入拟合集
pham -f p.par t.tim -set F0 205.93 -set NITS 2      # 设初值 / 迭代次数
pham -f p.par t.tim -epoch centre -nojump -norescale
pham -f p.par t.tim -residuals -writetim -newpar    # residuals.dat / out.tim / new.par
pham -f p.par t.tim -clock tt_bipm2019 -clkdir /extra/clocks -ephemeris DE440
pham -f a.par a.tim -f b.par b.tim                  # 一次调用处理多颗脉冲星
```

G5 golden 数据集的 post-fit 残差图（即上面 `--plot` 那行命令的输出）：

<p align="center">
  <img src="docs/assets/resid_time.png" alt="PHAMETRON 残差图（post-fit 残差 vs SAT）" width="640">
</p>

## 输入文件一眼看懂

PHAMETRON 直接读取标准 TEMPO2 格式——现有的 `.par`/`.tim` 无需改动。

`pulsar.par` —— 计时模型，每行一个参数，行尾 `1` = 拟合标志：

```text
PSRJ J0000+0000
RAJ  00:00:00.0000        0
DECJ +00:00:00.0000       0
F0   205.93089372975930   1     # 自转频率（Hz）—— 拟合
F1   -4.8737e-16          1     # 频率导数 —— 拟合
PEPOCH 55264.000000
TZRMJD 55264.50000000000
TZRSITE @
TZRFREQ 1400.000000
REFPHS TZR
EPHEM DE440
CLK TT(BIPM2019)
```

`observations.tim` —— TOA，FORMAT 1 五列：archive、频率（MHz）、SAT（MJD）、误差（μs）、观测站：

```text
FORMAT 1
fake0.rf 1400.000 55264.371234567891 13.48 @
fake1.rf 1400.000 55266.427386503121 12.11 @
fake2.rf 1400.000 55269.502174383201 14.02 @
fake3.rf 1400.000 55272.556901284732 11.90 @
```

`@` 是太阳系质心（不走钟/历表链）；真实观测站代码（`coe`、`pks`…）走完整
改正链。加 `BINARY BT` / `ELL1` / `DD` / … 即挂上二元模型（支持 13 个）。

## `--trace` —— 单 TOA 走遍流水线每一站

教学与调试的主工具：一条 TOA 穿过每一项改正，每站标注它贡献的量。

```
TOA #4  site=coe  sat=55276.6105273902  freq=1400.000000 MHz  err=13.750000 us
  clock_corrections    UTC(coe) -> UTC -> TAI -> TT(BIPM2019) = 66.1840273328488 s
  tt_tdb               TT-Teph = 0.0016169382939938 s, TT-TDB = 16.2551238046624 s
  barycentric_time     roemer = -499.035941102488 s, shapiro_sun = 9.27544e-05 s,
                       shapiro_planets = 7.29e-09 s, solar_wind = 1.0085e-05 s
  spin_phase           phase = 11742125.824 cycles (dt = 1089132.97 s since PEPOCH)
  residual_formation   r = fold(P - frac(P0)) - fold(P_tzr - frac(P0)); residual = r/F0
  => residual = -0.00242850081708431 s
```

## 测试与回归

```bash
ctest --preset debug              # 全部单元 + golden + 插件 + Python 测试
```

数值验收靠 golden 对拍套件（`tests/golden/`）：G1–G8 每组把一个功能域钉死在
TEMPO2 的输出上——纯自转残差、完整天文链、二元模型、拟合、jump/DMX、输出
文件——每组的数据、复现命令与容差见
[tests/golden/README.md](tests/golden/README.md)。对拍不一致必须修掉或写入
[docs/DEVIATIONS.md](docs/DEVIATIONS.md)，不允许静默漂移。

## 常见问题

| 现象 | 原因 / 处理 |
|------|-------------|
| `PHAMETRON environment path is not set` | 运行时数据目录未配置。`export PHAMETRON=/path/to/config`（安装程序会自动写入 shell rc）。 |
| `ClockFileError` 报出缺失区间 | 钟文件没覆盖某条 TOA 的历元——错误会列出缺口区间与受影响 TOA 数（TEMPO2 是警告后继续，我们是显式报错）。 |
| `-svdfit: SVD solver not implemented` | 预期行为：改用 QR 求解器；奇异系统可能取不同的（仍然合法的）最小范数解。`-dcf`/cholesky 拟合在 M5 噪声里程碑前会显式报错。 |
| 无显示器的机器上绘图失败 | 用文件设备：`--plot /tmp/r.ps/cps` 或 `--plot /tmp/r.png/png`（PostScript 只依赖 libc）。 |

## 设计文档

| 文档 | 内容 |
|------|------|
| [docs/DESIGN.md](docs/DESIGN.md) | 架构设计：组件化模型、参数注册表、流水线、学习路径 |
| [docs/PARITY.md](docs/PARITY.md) | TEMPO2 功能对齐清单与 CLI 兼容矩阵（§9 含逐选项状态） |
| [docs/DEVIATIONS.md](docs/DEVIATIONS.md) | 与 TEMPO2 的书面偏差记录 |
| [tests/golden/README.md](tests/golden/README.md) | golden 对拍复现步骤（G1–G8 数据集） |
| [third_party/README.md](third_party/README.md) | 第三方库：来源、布局、更新流程 |

## 许可证

PHAMETRON 自身代码采用 [MIT](LICENSE)。入树的第三方代码保留各自原许可：

| 组件 | 许可证 |
|------|--------|
| PGPLOT C11 重写版（`third_party/pgplot`） | 跟随原版 PGPLOT 条款——仅限**非商业**使用 |
| SOFA（`third_party/sofa`） | IAU SOFA Software License（内嵌于每个源文件头部；署名使用） |
| jpleph | public domain（Project Pluto 发布版） |
| spdlog | MIT |
| CLI11 | BSD-3-Clause |

构建出的 `pham` 二进制静态链接了入树的 PGPLOT，该组件随之带上非商业条款；
PHAMETRON 自身源码不受影响（MIT）。

## 致谢与引用

若 PHAMETRON 对你的工作有用，请通过 [CITATION.cff](CITATION.cff) 引用，并致谢
它所立足的基础：

- **TEMPO2** —— Hobbs, Edwards & Manchester 2006, MNRAS 369, 955；Edwards,
  Hobbs & Manchester 2006, MNRAS 372, 1549。科学基准与运行时数据（钟文件、
  历表、观测台表）。
- **PINT** —— Luo et al. 2021, ApJ 911, 45。组件化/注册表代码结构。
- **IAU SOFA** —— 天球到 terrestrial 变换链。

## 命名

PHAMETRON 是一个逻辑自洽、且在当前脉冲星计时软件生态中未见明显撞名的候选名。
它由 Phase（相位）与 Metron（希腊语"度量"）拼接而成，语义指向"相位度量"：
脉冲星计时的核心观测量正是脉冲到达相位，拟合的目标也是相位残差。
命令行可简写为 `pham`。
