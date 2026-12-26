# Phametron 设计方案

状态：v1 草案（2026-12-22）
定位：现代 C++17 脉冲星计时引擎——TOA 预测、残差计算、计时模型拟合。
数值参照物：TEMPO2（所有物理结果以 TEMPO2 为 golden 基准对拍，见 [PARITY.md](PARITY.md)）。
结构范本：**PINT**（Python）——组件化、参数自描述、单 TOA 可追踪；本文把它的可学习性
搬进 C++（科学基准学 TEMPO2，代码结构学 PINT）。
姊妹项目：[Phasotron](../phasotron)（折叠引擎），工程约定与其保持一致。

---

## 1. 设计目标与不变量

1. **数值正确性高于一切**：同一段 `.par`/`.tim`，Phametron 与 TEMPO2 的残差相对偏差
   必须 < 1e-15（double 域），凡不一致处须能指出公式或实现差异。
2. **可读性、可维护性优先**：小函数、单一职责、显式数据流；禁止上帝对象与全局可变状态。
3. **可学习性（PINT 式）**：一个新接手的人应当能顺着一条 TOA 走完整条链路读懂全部物理：
   组件自述、参数自述、每一步可单独打印、每处公式有文献出处（§15 学习路径）。
4. **扩展成本低**：新增一个计时参数、一个二元模型、一种噪声过程，各自只需改动 1–2 个文件
   （一个注册条目 + 一个实现文件），不改核心框架。
5. **以 TEMPO2 教训为反面清单**（见 §2），每一条都在结构上有对应对策。

---

## 2. TEMPO2 教训 → Phametron 对策

| # | TEMPO2 的问题 | Phametron 对策 | 落点 |
|---|---------------|----------------|------|
| 1 | `pulsar` 上帝对象：~300 字段混装参数、TOA、拟合、噪声、插件状态 | 组合式小结构：`TimingModel` / `ToaSequence` / `ToaCache` / `NoiseModel` / `FitState` | §7 |
| 2 | 输入数据与计算缓存混在 `observation` 里（~100 字段） | `ToaInput`（只读输入）/ `ToaCache`（可整体丢弃重建的中间量）分离 | §7.2 |
| 3 | 固定数组上限（MAX_OBSN=20000 等） | 全部 `std::vector`，无上限 | §7.2 |
| 4 | 全局可变状态 + `psr[0]` 当配置用 | 无全局可变量；`RuntimeConfig` 显式传入 | §7.4 |
| 5 | 12 连 `strcmp` 分发二元模型；3026 行逐参数 if 解析 | `BinaryModel` 注册表 + 数据驱动 `ParameterRegistry` | §8 |
| 6 | `(psr, p, i, ...)` 裸索引传参 | 小上下文结构 `TimingContext`，成员自带语义 | §7.5 |
| 7 | 手工 malloc/free 参数数组，复制泄漏 | AOS 参数值 + RAII，无裸 new/delete | §7.3 |
| 8 | 668 处 strcpy/sprintf | `std::string` / `fmt::format`，禁止裸字符缓冲 | §6 |
| 9 | 隐式流水线调用顺序、历表算两遍解迭代依赖 | 显式 `PipelineStage` 列表，依赖写明 | §9 |
| 10 | 日志是 printf/logmsg 散沙 | 模块化 spdlog 日志（照搬 Phasotron） | §4 |

---

## 3. 工程布局与构建

与 Phasotron 完全同构：

```
phametron/
├── include/phametron/          # 公共头文件（安装；不依赖 spdlog 等三方库）
│   ├── core/
│   │   ├── error.hpp           # Error + ErrorCode + to_string
│   │   ├── log.hpp             # 日志公共接口（仅依赖 <string>，不含 spdlog）
│   │   ├── time.hpp            # MJD / Seconds 强类型与历法转换
│   │   ├── units.hpp           # 单位常数与换算（TSUN、KPC/S、MASYR2RAD…）
│   │   ├── long_double.hpp     # using long_double = long double;（预留 __float128）
│   │   └── config.hpp          # RuntimeConfig（历表选择、单位制、坐标框架…）
│   ├── io/
│   │   ├── parfile.hpp         # ParFile 读取（带行号报错）
│   │   └── timfile.hpp         # TimFile 读取（带行号报错）
│   ├── observatory/observatory.hpp   # 观测台表与位置/速度
│   ├── clock/clock_chain.hpp   # 时钟改正链（UTC(观测台)→TAI→TT(TDB)）
│   ├── ephemeris/
│   │   ├── ephemeris.hpp       # Ephemeris 接口（太阳系天体位置/速度）
│   │   └── jpl_ephemeris.hpp   # DE405/DE440 读取实现（calceph 后端可选）
│   ├── model/
│   │   ├── timing_model.hpp    # TimingModel 组合类 + TimingContext
│   │   ├── parameter.hpp       # ParameterValue / ParameterRegistry
│   │   ├── spindown.hpp        # F0..Fn 自转相
│   │   ├── astrometry.hpp      # RAJ/DECJ/PM/PX 位置与 Roemer/Shklovskii
│   │   ├── dispersion.hpp      # DM / DMX 色散延迟
│   │   ├── solar_system.hpp    # 行星星历项 + 太阳 Shapiro
│   │   └── binary/binary_model.hpp   # BinaryModel 接口 + 注册表
│   ├── fit/
│   │   ├── fitter.hpp          # LinearFitter 接口（Normal/QR/SVD 可换）
│   │   └── noise_model.hpp     # EFAC/EQUAD/TNDM…（M4 起）
│   ├── pipeline/pipeline.hpp   # PipelineStage 列表与固定执行顺序
│   └── residuals/residuals.hpp # 对外主入口：计算残差、导数矩阵
├── src/                        # 实现文件，目录结构与 include 一一对应
│   ├── internal/               # 仅源码树可见：log_macros.hpp 等（不安装，含 spdlog）
│   └── model/binary/dd.cpp     # 具体模型实现
├── apps/pham.cpp               # 最薄 CLI（解析参数→组装 pipeline→执行）
├── tests/unit/                 # 每模块单元测试（gtest）
├── tests/golden/               # TEMPO2 对拍回归（数据 + 比对工具）
├── docs/                       # 设计文档先行
└── third_party/spdlog/         # 与 Phasotron 同一份 vendored spdlog
```

构建：CMake ≥ 3.18 + C++17 + presets（`debug` / `release` / `asan`），警告集与 Phasotron 相同
（`-Wall -Wextra -Wpedantic -Wshadow -Wnon-virtual-dtor -Wcast-align -Woverloaded-virtual`）。
公共头文件零三方依赖；spdlog 只出现在 `src/internal/`。

---

## 4. 日志系统（照搬 Phasotron）

机制与 `phasotron::log` 完全一致，仅改命名空间与宏前缀。实现直接移植
`phasotron/src/core/log.cpp`、`phasotron/src/internal/log_macros.hpp`。

### 4.1 接口

```cpp
namespace phametron::log {
enum class Level { Trace, Debug, Info, Warn, Error, Critical, Off };
struct Config {
    Level       default_level = Level::Warn;  // 库默认安静；CLI 设为 Info
    bool        color         = true;
    std::string log_file;                     // 可选轮转文件 sink（10 MiB × 3）
    std::string pattern = "[%Y-%m-%d %H:%M:%S.%e] [%^%l%$] [%n] %v";
};
void init(const Config& cfg = {});            // 线程安全、幂等；只写 stderr 不碰 stdout
void set_level(Level level);
void set_module_level(std::string_view module, Level level);
void configure_levels(std::string_view spec); // "debug" 或 "fit:debug,io.timfile:trace"
std::optional<Level> parse_level(std::string_view text) noexcept;
}
```

### 4.2 宏（定义于 `src/internal/log_macros.hpp`，不安装）

- `PHAMETRON_LOG_TRACE/DEBUG/INFO/WARN/ERROR/CRITICAL(module, fmt, ...)`
  —— 每行自带 `[file:function@line] ` 位置前缀；`should_log()` 先于格式化，关闭的日志近零开销。
- `PHAMETRON_THROW(error_code, fmt, ...)` —— 唯一的失败原语：先以 Error 级记录一次
  （含位置前缀），再抛出携带同一消息的 `phametron::Error`。CLI 顶层不再重复记录。

```cpp
PHAMETRON_LOG_DEBUG("clock", "chain has {} corrections for site {}", n_corrections, site_id);
PHAMETRON_THROW(ParFileError, "unknown parameter '{}' at line {}", name, line_number);
```

### 4.3 模块名约定

| 模块名 | 覆盖内容 |
|--------|----------|
| `core` | 时间/单位基础件 |
| `io.parfile` / `io.timfile` | 参数/TOA 文件解析 |
| `observatory` | 观测台表加载与查询 |
| `clock` | 时钟改正链 |
| `ephemeris` | 行星/太阳历表 |
| `model` / `model.binary` / `model.binary.dd` … | 计时模型各组件（子模块可单独调级） |
| `pipeline` | 阶段调度与耗时 |
| `fit` | 拟合过程（设计矩阵规模、迭代、收敛） |
| `cli` | 命令行入口 |

CLI：`--log-level "debug"` 或细粒度 `"model.binary.dd:debug,fit:info"`；
环境变量 `PHAMETRON_LOG_LEVEL` 同语义。`-noWarnings` 通过
`log::set_warnings_suppressed(true)` 过滤 Warn 级输出（错误/信息日志保留），
对应 TEMPO2 `noWarnings=2`。

### 4.4 计时横幅

对应 TEMPO2 的 `logtchk`（阶段耗时检查）：流水线每阶段用 RAII `ScopedTimer`
在 Debug 级输出 `"clock_corrections completed (3.21 ms)"`；CLI 以 Info 级输出一次性的
阶段汇总表（阶段名、TOA 数、耗时），替代 TEMPO2 的 `[TEMPO2 VERSION:]` 横幅噪音。

---

## 5. 错误处理

`phametron::Error` + `ErrorCode` 枚举，与 Phasotron 对齐，另加领域码：

```cpp
enum class ErrorCode {
    InvalidArgument, OutOfRange, FileNotFound, IoError,
    UnsupportedFormat, InvalidState, NumericalError, NotImplemented,
    // Phametron 领域新增：
    ParFileError,      // .par 解析失败（消息带行号）
    TimFileError,      // .tim 解析失败（消息带行号）
    ClockFileError,    // 时钟文件缺失/时间不覆盖
    EphemerisError,    // 历表缺失/时间范围不覆盖
    ConvergenceError,  // 拟合不收敛/奇异矩阵
};
```

规则：
- 所有解析类错误必须带 `file:line`，由 IO 层格式化进消息。
- 不允许 `exit()`/`abort()` 出现在库代码中；只抛 `Error`。
- 不用异常做正常控制流（如 TOA 被标记删除不是错误，是数据状态）。

---

## 6. 命名与注释规范（可读性硬约束）

### 6.1 命名

| 对象 | 风格 | 示例 |
|------|------|------|
| 类型/类/枚举 | PascalCase | `TimingModel`, `ToaInput`, `BinaryModel` |
| 函数/方法 | snake_case | `compute_barycentric_time()`, `binary_delay()` |
| 成员变量 | 尾下划线 | `site_arrival_time_`, `n_observations_` |
| 常量 | k 前缀 | `kSpeedOfLight`, `kSolarMassTime` |
| 命名空间 | 全小写 | `phametron::model::binary` |
| 宏 | 全大写前缀 | `PHAMETRON_LOG_INFO`, `PHAMETRON_THROW` |

**禁止含糊命名**（TEMPO2 之痛）：
- 禁止裸索引语义参数：`(pulsar, observation_index, parameter_id)`，不用 `(psr, p, i, ipos)`。
  仅当循环变量在紧邻循环体内含义自明时可用 `i/j/k` 作纯计数器。
- 禁止无解释缩写：领域标准缩写见 §6.2 白名单；白名单之外的缩写必须展开
  （`bclt` → `barycentric_light_travel_time`，`ne_sw` → `solar_wind_electron_density`）。
- 物理量命名带单位后缀（当类型不承载单位时）：
  `orbital_period_days`、`spin_frequency_hz`、`dispersion_delay_seconds`、`proper_motion_mas_per_year`。
- 布尔量读作判断句：`is_fitted`、`has_time_coverage`、`apply_shapiro_delay`。

### 6.2 领域缩写白名单（进 docs/GLOSSARY.md，持续维护）

`toa, mjd, tdb, tt, tai, utc, ut1, ssb, bary(-centric), dm, dispersion, roemer,
shapiro, shklovskii, spin/orb(ital), raj/decj(赤经赤纬 J2000), pm(ra/dec)(自行),
tzr(TZRMJD/TZRFRQ 参考相位), efac/equad(误差因子/正交误差), ifunc(插值函数),
dmx(DM 阶跃), wave(正弦波噪声)`。

### 6.3 注释规范（注释要多，且多在点上）

- **文件头**：本文件职责一句话 + 领域背景两三句 + 参考文献
  （如 `Hobbs, Edwards & Manchester 2006, MNRAS 369, 655`、`Edwards et al. 2006, MNRAS 372, 1549`
  或 DAMour & Deruelle 1986，具体到节/式）。
- **每个公共类/结构**：角色、不变量、单位约定、线程安全说明。
- **每个公共函数**：做什么、参数物理含义与单位、返回值、失败时抛什么。
- **每处物理公式**：引用出处（论文 + 公式编号），并在声明处标注单位：
  ```cpp
  // Roemer delay: 光行时项，地球-脉冲星视线投影。单位：秒。
  // Edwards et al. 2006, Eq. (23)。正号 = 观测台朝向脉冲星运动时 TOA 提前。
  const long_double roemer_delay_seconds = dot_product(observatory_position, pulsar_unit_vector);
  ```
- **注释 why 与物理含义，不注释 what**；`// 增加迭代次数`（what）不合格，
  `// TT-TDB 一阶展开在 1e-8 s 精度内收敛，两次即可，三次无变化`（why）合格。
- 单位制约定写进 `docs/GLOSSARY.md` 并在 `core/units.hpp` 文件头重申：
  内部时间一律 **秒**（历表位置以光秒计，与 TEMPO2 一致），MJD 以天计。

---

## 7. 核心数据模型

### 7.1 强类型时间（消灭裸 double 时间）

```cpp
// core/long_double.hpp
using long_double = long double;   // 全库高精度实数；预留 __float128 后端切换点

// core/time.hpp —— 包装 struct 而非 alias，编译期阻止天/秒混用
struct MJD      { long_double days; };      // 简化儒略日（天）
struct Seconds  { long_double value; };     // 相对某纪元的秒
struct JulianYearYears { long_double value; };
```

时间标度转换是**显式链条**：`utc(observatory) → tai → tt → tdb`，每一步一个纯函数、
一个单元测试（对照 IERS 公布值）。禁止任何"顺手加减"的时间运算。

### 7.2 TOA：输入与缓存分离

```cpp
// timing/toa.hpp
/// 一条 TOA 的不可变输入。只含观测者提供的数据，不含任何派生量。
struct ToaInput {
    MJD          site_arrival_time;          // 观测台站钟面到达时间 (UTC 标度记法)
    double       observing_frequency_mhz;    // 观测中心频率
    double       toa_uncertainty_us;         // TOA 误差
    std::string  observatory_id;             // 观测台站代码（obsys 表主键）
    std::vector<ToaFlag> flags;              // .tim 中的 -flag value 对
    std::string  source_file;                // 出处（报错与追溯用）
    int          source_line = 0;
    bool         is_deleted = false;         // 标记删除，不参与拟合
};

/// 一条 TOA 的计算缓存。由流水线各阶段按序填充，可整体丢弃重建；
/// 结构变更不影响 ToaInput，重启计算零成本。
struct ToaCache {
    MJD        barycentric_arrival_time;     // 无限频率质心到达时间
    Seconds    roemer_delay;
    Seconds    dispersion_delay;
    Seconds    binary_delay;
    Seconds    shapiro_delay_solar_system;
    // …各阶段自己的中间量；一律 public 成员 + 注释单位
};

class ToaSequence {                           // 替代 TEMPO2 的 obsn 定长数组
    std::vector<ToaInput> inputs_;
    std::vector<ToaCache> cache_;             // 与 inputs_ 平行；无数量上限
public:
    ToaCache&       cache(std::size_t observation_index);
    const ToaInput& input(std::size_t observation_index) const;
    // 不暴露裸 vector，所有访问带下标语义
};
```

### 7.3 参数：AOS 值对象 + 注册表

```cpp
// model/parameter.hpp
/// 单个参数的当前值与拟合状态（对应 TEMPO2 parameter 的 8 个平行数组，改为一个对象）。
struct ParameterValue {
    std::string name;              // "F0"、"PB"、"T0"——注册表里的规范名
    long_double value = 0;         // 当前值（单位见 ParameterDescriptor）
    long_double uncertainty = 0;   // 拟合后误差
    long_double prefit_value = 0;  // 拟合前快照（报告用）
    bool        is_fitted = false; // 是否参与本次拟合
    bool        is_set = false;    // .par 中是否出现
    int         array_index = 0;   // 数组参数（如 DMX、WAVE）的第几个元素
};

/// 一个参数种类的全部元知识——注册表条目（数据驱动，取代逐参数 if-else）。
/// 对齐 PINT 的自描述参数（p.floatParameter(unit=..., description=...)）：
/// 参数表文档从注册表自动生成，读代码即读文档。
struct ParameterDescriptor {
    std::string name;              // 规范名
    std::vector<std::string> aliases;
    std::string units;             // 用于报错信息与输出表头（如 "Hz"、"MCLK"、"deg"）
    std::string description;       // 一句话物理含义——自动生成参数文档表用
    std::string reference;         // 出处（论文+式号），与注释呼应
    bool        per_array_element = false;
    // 解析：文本行 → 设置到模型（例如 F0 行解析出值+误差并 is_set=true）
    void (*apply_to_model)(TimingModel&, const ParsedParLine&);
    // 导数：∂残差/∂参数（解析实现；为空则拟合器用数值微分兜底）
    long_double (*derivative)(const TimingContext&, const ParameterValue&, int component);
    // 拟合后更新（例如由 F0/F1 重排 T0 的模型内部状态）
    void (*update_after_fit)(TimingModel&, const ParameterValue&);
};
```

`ParameterRegistry` 是全局只读表（程序启动时填充，此后不变——只读注册表不是被禁的全局可变状态）。

### 7.4 无全局可变状态

- TEMPO2 的 `MAX_PSR`、`forceGlobalFit`、`veryFast`、时钟路径、`psr[0].useCalceph` 全部废除。
- 代之以一个值对象 `RuntimeConfig`（历表种类、单位制 SI/TDB、坐标框架 IAU2000B/TEMPO、
  数据文件搜索路径、日志配置），在 CLI 入口构造，**显式传递**给每个需要它的组件。
- 唯一允许的全局：日志 Registry（Phasotron 同款，本身互斥保护）与只读 ParameterRegistry/BinaryModelRegistry。

### 7.5 上下文结构取代裸索引传参

```cpp
/// 计算某 TOA 残差导数时所需的一切——六个裸参数的替代品。
struct TimingContext {
    const TimingModel&  model;              // 当前计时模型（只读）
    const ToaInput&     input;              // 当前 TOA 输入（只读）
    const ToaCache&     cache;              // 当前 TOA 已算出的中间量
    const RuntimeConfig& config;
    std::size_t         observation_index;  // 用于按 TOA 缓存/报告
};
```

---

## 8. 计时模型：分层组合 + 两个注册表

### 8.1 延迟与相位分离（PINT 式组件化，替代上帝对象）

TEMPO2 的 `formResiduals` 是 2500 行单体。PINT 把模型拆成可独立测试的组件
（SpinDown / Astrometry / DispersionDM / SolarSystem / BinaryDD…），再分**延迟**与
**相位**两类。Phametron 采用同一形状（C++ 版）：

```
barycentric TOA = site TOA
                + Σ delay_components(...)      ← 钟改正、Roemer、Shklovskii、
                                                 爱因斯坦、色散、太阳风、Shapiro、二元
总相位 = reference_phase                        ← TZRMJD/TZRFRQ 或 PEPOCH 策略
       + Σ phase_components(...)                ← 自转多项式、（二元内部相位策略）
残差    = (预测相位 − 观测相位) / f_at_toa      ← 转回时间
```

两类组件接口分开——延迟合成 BAT，相位合成总数，各自的依赖一目了然：

```cpp
/// 延迟组件：该物理过程引入的时间延迟（秒）。实现：Roemer、Dispersion、BinaryDD…
class DelayComponent {
public:
    virtual ~DelayComponent() = default;
    virtual std::string_view name() const = 0;
    virtual Seconds delay(const TimingContext& ctx) const = 0;
};

/// 相位组件：该物理过程累计的相位（周期数）。实现：Spindown、相位参考。
class PhaseComponent {
public:
    virtual ~PhaseComponent() = default;
    virtual std::string_view name() const = 0;
    virtual long_double phase(const TimingContext& ctx) const = 0;
};
```

`TimingModel` 是组件的**组合容器 + 参数宿主**：`std::vector<unique_ptr<DelayComponent>>`
与 `std::vector<unique_ptr<PhaseComponent>>`，不持有几百个平铺字段。
每个组件自带 `register_parameters()`——PINT 的 `setup()` 对应物。

### 8.2 BinaryModel 注册表（取代 12 连 strcmp）

```cpp
// model/binary/binary_model.hpp
class BinaryModel : public PhaseComponent {
public:
    /// 从 .par 的 BINARY 行之后的参数行构造；未知参数抛 ParFileError。
    virtual void configure(const std::vector<ParsedParLine>& par_lines,
                           const ParameterRegistry& registry) = 0;
    /// 注册本模型的参数（PB/A1/ECC/OM/…），供解析与拟合查表。
    virtual void register_parameters(ParameterRegistry& registry) const = 0;
    /// BT/DD/ELL1/… 各自的文献出处写在实现文件头。
};

/// 名字 → 工厂。启动时注册，运行期只读。
const BinaryModelRegistry& binary_model_registry();   // "BT"→make_bt, "DD"→make_dd, …
```

CLI/pipeline 侧：`binary_model_registry().create(psr_par.binary_model_name)`——
查表失败即报 `ParFileError("unsupported binary model 'XYZ'")`，
错误消息列出所有已注册名字。**新增二元模型 = 新增一个实现文件 + 一行注册，零处改动框架。**

### 8.3 导数策略

- 有解析式（自转、Roemer、DM）：实现 `ParameterDescriptor::derivative`，单元测试对照
  数值微分（中心差分，步长自动缩放到导数尺度）验证。
- 只有数值式（部分复杂二元项）：`derivative` 为空，拟合器走数值微分兜底，
  并在 `fit` 模块 Debug 级记录哪些参数在用数值导数。

---

## 9. 残差流水线（显式阶段，顺序即文档）

对应 TEMPO2 的 `formBatsAll → formResiduals`，但阶段是**显式声明、顺序固定、可计时**的：

```cpp
// pipeline/pipeline.hpp
class PipelineStage {
public:
    virtual ~PipelineStage() = default;
    virtual std::string_view name() const = 0;
    /// 声明依赖：本阶段要求哪些缓存字段已被上游填好（调试期校验，运行期零开销）。
    virtual std::span<const std::string_view> requires_fields() const = 0;
    virtual void apply(Session& session, std::span<ToaCache> caches) const = 0;
};

// 固定顺序（在 Pipeline::standard() 里构造，注释写明为什么是这个顺序）：
//  1. clock_corrections      —— 钟面 UTC → TT(TDB)；必须最先，后续都以 TT 为标度
//  2. ephemeris_lookup       —— 各 TOA 时刻的地球/行星状态向量；一次到位（不做 TEMPO2
//                               的 TT-TB 先粗算再重算的两遍 hack，改显式两阶段）
//  3. observatory_geometry   —— 观测台自转位置/速度 → 质心框架
//  4. barycentric_time       —— Roemer + Shklovskii + 爱因斯坦延迟
//  5. dispersion_delay       —— DM/DMX（频率相关）
//  6. solar_system_shapiro   —— 太阳/行星 Shapiro
//  7. binary_delay           —— 二元模型
//  8. residual_formation     —— 相位差 → 时间残差
```

每阶段：RAII 计时（`ScopedTimer`）、阶段入口 Debug 日志、结果摘要 Info 日志
（`"barycentric_time: 512 TOAs, max |roemer| = 500.12 s"`）。
`requires_fields()` 在 Debug 构建下校验上游确实填了所依赖的缓存字段，防乱序。

---

## 10. 拟合器

```cpp
// fit/fitter.hpp
/// 线性最小二乘拟合器接口：实现可替换，结果类型统一。
class LinearFitter {
public:
    struct Solution {
        std::vector<long_double> parameter_updates;   // Δ参数
        std::vector<long_double> uncertainties;
        double chi_squared;
    };
    virtual Solution solve(const DesignMatrix& design,
                           const WeightVector& weights) const = 0;
};
// 实现：NormalEquationsFitter（对照 TEMPO2 默认路径）、QrFitter、SvdFitter（病态系统）。
// cholesky 噪声协方差路径（TEMPO2 的 -dcm/covar）在 M4 引入 NoiseModel 后接入。
```

拟合循环 = `build design matrix（用 ParameterRegistry 导数）→ solve →
apply updates（走 update_after_fit）→ 重算残差 → 收敛判断`，
每轮在 `fit` 模块 Info 级输出一行：迭代号、chisq、最大相对参数变化。

---

## 11. IO

- `ParFile`：逐行 tokenize；参数名经 `ParameterRegistry` 归一（含别名）；未识别参数
  默认 Warn 并保留原文（输出 .par 时原样带回——保真），`--strict-par` 时升级为抛错。
  所有错误带 `文件名:行号`。
- `TimFile`：MODE/TIME/EPOCH/JUMP 段语义逐一对齐 TEMPO2；flags 保序保留；
  `SKIP`/`TIME` 等改写 TOA 的指令必须留痕（`ToaInput::source_line` 可追溯到原行）。
- 输出（新 .par、残差表）格式与 TEMPO2 可互读，方便对拍与用户迁移。

---

## 12. 测试与 TEMPO2 对拍（golden 回归）

三层：

1. **单元测试**（tests/unit，gtest）：每模块独立。重点——时间转换对照 IERS 表、
   解析导数对照数值微分、各二元模型在文献算例上的闭式值、par/tim 解析器错误路径。
2. **golden 对拍**（tests/golden）：
   - 用 TEMPO2 对一组精选 `.par/.tim`（覆盖：纯自转、astrometry+行星项、BT/DD/ELL1
     各二元模型、DMX、jump、ifunc、拟合输出）生成基准残差与拟合参数。
   - 比对工具 `tests/golden/compare_residuals`：逐 TOA 相对偏差 < 1e-15 通过；
     不一致时输出前 10 个最大偏差明细。
   - **对拍失败不许跳过测试糊弄**：要么找到并修复实现差异，要么在
     `docs/DEVIATIONS.md` 里书面记录公式差异及理由（参考 Phasotron 对 dspsr 半通道
     转核的处理方式）。
3. **sanitizer**：`asan` preset（ASan+UBSan）跑全部测试，入库前零告警。

---

## 13. 扩展指南（写给未来的自己）

| 想加什么 | 改哪里 | 步骤数 |
|----------|--------|--------|
| 新计时参数（如新轴参数） | 实现文件里写 `ParameterDescriptor` + 注册 + 导数；需要新物理则加 PhaseComponent | 1–2 文件 |
| 新二元模型 | `src/model/binary/<name>.cpp` 实现 `BinaryModel` + 注册表加一行 + 文献注释 | 1–2 文件 |
| 新噪声过程 | 实现 `NoiseModel` + 在 FitStage 组装权重/协方差 | 1–2 文件 |
| 新观测台站格式 | `observatory` 模块加 loader，注册进表 | 1 文件 |
| 新历表后端 | 实现 `Ephemeris` 接口 + RuntimeConfig 选择 | 1 文件 |
| 新 CLI 子命令 | `apps/` 新薄入口，复用 pipeline | 1 文件 |

每次扩展的要求：文献出处注释、单元测试、golden 基准更新（若影响数值）。

---

## 14. 里程碑

| 里程碑 | 内容 | 验收 |
|--------|------|------|
| M1 | core（log/error/time/units）+ par/tim 读取 + 自转模型残差 + **trace 模式** | 与 TEMPO2 对拍通过（纯自转组）；`--trace` 输出可读且逐项对得上 |
| M2 | astrometry + 历表 + 观测台 + 太阳 Shapiro | 对拍通过（astrometric 组） |
| M3 | BinaryModel 注册表 + BT/DD/ELL1 | 对拍通过（二元组） |
| M4 | 拟合（线性三实现 + jump/DMX + 噪声权重） | TEMPO2 拟合参数与误差一致 |
| M5 | 完整流水线打磨、CLI、文档、DEVIATIONS 定稿 | 全部 golden + asan 通过 |

---

## 15. 学习路径与教学特性（PINT 式可学习性）

**这是本项目的第一公民需求，不是附属品**：代码库要能让作者自己"慢慢学习"，
每个设计决定都先问"一个新人顺着读能不能懂"。

### 15.1 单 TOA 追踪（trace 模式）

PINT 让你能逐项打印每条 TOA 的延迟构成。Phametron 内建一等公民支持：

```
$ pham -f pulsar.par obs.tim --trace 42        # 追踪第 42 条 TOA
TOA #42  site=PKS  sat=55264.37123456789  freq=1369.000 MHz  err=13.48 us
  1. clock_corrections        +1.234567890e-03 s   (UTC(obs)→TT: 2 段钟链 + TAI-UTC 闰秒×3)
  2. tt_tdb                   +5.123456789e-07 s   (爱因斯坦延迟, ifteph)
  3. observatory_geometry     地心位置 (…), 极移 …
  4. roemer                   +4.987654321e+02 s   (Edwards 2006 Eq.23)
  5. shklovskii               +1.2e-10 s
  6. dispersion               +1.345678901e-03 s   (DM=15.009, DM_CONST=2.41e-4)
  7. solar_wind               +3.2e-09 s           (NE_SW=4)
  8. shapiro_sun              -6.7e-08 s
  9. binary_dd                +1.234567890e-02 s   (DD 模型, PB=1.2d, gamma=…)
 10. total_bat = …
 11. phase(自转) = …            residual = +1.234 us
每一步：名称、数值、单位、出处注释。--trace 接受 TOA 序号或 MJD。
```

实现：流水线每阶段把该 TOA 的贡献追加到 `ToaCache::trace_log`（仅 trace 构建路径计算），
CLI 侧格式化。这一特性同时是**最好的调试器**——残差异常先 trace 再看。

### 15.2 自生成文档

- **参数总表**：`docs/parameters.md` 由 `tools/dump_params`（链接库）从
  `ParameterRegistry` 自动生成——名称、别名、单位、描述、出处、所属组件。
  注册表更新文档随之更新，不存在两套参数文档漂移。
- **二元模型总表**：`docs/binary_models.md` 同法，从 `BinaryModelRegistry` 生成。
- 每个组件的 `description()` 既是注册表字段也是文档源。

### 15.3 循序渐进阅读顺序（写进 docs/LEARNING_PATH.md）

```
第 1 步  core/time.hpp        强类型时间与历法——读懂 MJD/Seconds 与转换链
第 2 步  io/parfile           一行 .par 如何变成 ParameterValue
第 3 步  model/spindown       最简单的组件：F0..Fn 相位——组件接口的模板
第 4 步  pipeline             8 个阶段的顺序与依赖（对着 --trace 输出读）
第 5 步  model/astrometry     Roemer/Shklovskii——第一个非平凡物理
第 6 步  clock + ephemeris    数据文件如何被解析成改正链
第 7 步  model/binary/dd      完整的二元模型——注册表 + 文献公式
第 8 步  fit                  设计矩阵怎么组装、拟合并回写参数
每步配 1 个单元测试作为可运行示例；测试即教程。
```

### 15.4 对开发者日常的强约束

- 组件不互访内部状态：组件间只通过 `TimingContext` 与注册的参数交流——
  读任意一个组件文件不需要先读完其他组件。
- 每个组件文件自包含其物理背景注释，不要求读者跳转别处补课。
- `--trace` 与单元测试对照数值微分，是学习"这个参数导数到底对不对"的两大工具，
  文档在 LEARNING_PATH 中示范两者。

---

## 16. 插件机制：编译期注册表 + 自有 C ABI 运行期分析插件

TEMPO2 的插件机制实证分析（tempo2.C:310-610）：`dlopen("<名>_<机器>_plug.t2",
RTLD_GLOBAL)` → `dlsym("plugVersionCheck")` 字符串比对版本 → 入口
`graphicalInterface`/`tempoOutput` 拿到**整个 pulsar 结构体数组**。

| TEMPO2 dlopen 的优点 | TEMPO2 dlopen 的缺点 |
|----------------------|----------------------|
| 运行期扩展、核心不重编译；15 年 68 个插件生态 | 结构体布局即 ABI：tempo2.h 任何变更全量重编译，**上帝对象被焊死在插件 API 上**——核心重构被生态冻结 |
| 零限制灵活（plk 交互拟合 GUI 即证） | 零封装：插件写任意字段/全局变量，不变量无法维护；`RTLD_GLOBAL` 符号互染 |
| GUI 共享内存态零拷贝 | 版本偏斜静默破坏；插件不进 CI、质量不可控；崩溃无隔离 |

**Phametron 的选择：不保留 TEMPO2 的 `pulsar` 结构体 ABI。** 核心物理扩展走编译期
注册表；分析类外部扩展提供**自己的、值语义的版本化 C ABI**（不是 C++ 对象 ABI）。

| 层 | 扩展什么 | 机制 | 落点 |
|----|----------|------|------|
| L1 编译期注册表 | 新参数/二元模型/噪声/约束/相位延迟组件 | 各 Registry + 实现文件一行注册，类型安全，框架零改动 | 已落地（参数/二元模型/组件注册表） |
| L2 库 API | 分析工具（谱估计、模拟、批处理） | 直接链接 phametron_* 目标 + 公共头 | M4 起持续充实 |
| L3 CLI + Python 绑定 | 交互 GUI（plk 用例）、脚本、可视化 | 自有 C ABI（`bindings/python/phametron_capi.h`）+ 纯标准库 ctypes 包 `phametron`（离线优先，不依赖 pybind11/Python 开发头文件）；含 TOA 预处理、插件调用/捕获/目录、GLS、GlobalSession 多脉冲星联合拟合；PGPLOT 绘图为库内 plot 模块（`third_party/pgplot` vendored，离线编译） | 已落地（M5z，docs/PYTHON.md，DEVIATIONS #61/#65/#66） |
| L4 运行期分析插件（可选） | 输出/分析/统计类插件 | 自有 C ABI：`include/phametron/plugin/plugin_api.h` + `phametron::plugin` 管理器；`dlopen(..., RTLD_NOW\|RTLD_LOCAL)`，入口 `pham_plugin_entry_v1(uint32_t)`，只传不透明 host（日志/argv/参数/天空状态/导数/重拟合/写 par/autoDM/averageData stride/多 flag tim 编辑/批处理回调）、值快照 `pham_dataset_v1` + 扩展 `pham_toa_extras_v1`/`pham_fit_info_v1` 和纯 C 回调表 | 已落地（M5z，DEVIATIONS #59/#63/#64/#65/#66；已移植 general2/exportres/matrix/add_pulseNumber/storeTNDM/flagOutliers/autoDM/averageData/angle/fixData/grTemplate/plotMany/plk/quickplot/splk） |

**L4 规则与约束**

- 插件是共享库（Linux `.so` / macOS `.dylib` / Windows `.dll`），导出
  `pham_plugin_entry_v1`；描述符 `pham_plugin_v1` 带 `abi_version` 与
  `struct_size`，宿主双重校验；插件在入口收到宿主 ABI 版本，不兼容时返回
  `nullptr`。
- 边界上只有 POD / 指针 / 长度：`pham_host_v1`（日志、插件 argv、参数查询、
  天空状态、设计矩阵导数、单/多 flag TIM 编辑、重拟合、写 par、autoDM 网格服务、
  averageData 逐 stride 读取/重定历元/拟合/伪 TOA 迭代、多脉冲星批处理位置/总数）、
  `pham_dataset_v1`（pulsar 名 + SAT/BAT/残差/误差/
  频率/删除标记/台站数组）与其尾部扩展
  `pham_toa_extras_v1`（flags、高精度时间/相位/pulseN、时钟链、延迟分量、几何
  向量、TempoNest 信号/误差）和 `pham_fit_info_v1`（协方差与 matrix 显示标签）；
  **不传 `std::string`/`std::vector`/`TimingModel`**，跨边界异常由宿主捕获。
  同 ABI 版本内只做尾部追加，插件以 `struct_size` 判断可用字段。
- 搜索路径：`PHAM_PLUGIN_PATH`（平台路径分隔符）、`$PHAMETRON/plugins`、
  命令行 `--plugin-dir`。发现阶段坏库/ABI 不匹配只警告跳过；显式请求的路径/
  名称失败则报错。同名冲突保留首个。
- 内置插件与动态插件使用完全相同的 `pham_plugin_v1` 描述符与执行路径：
  `residuals_csv`（写 `residuals.csv`）、`residual_stats`（写
  `residual_stats.json`）、`general2`（TEMPO2 general2 模板输出，全部 token 与
  `-s`/`-file`/`-outfile`）、`exportres`（写 `out.res`）、`matrix`（协方差相关
  矩阵，`-result`/`-tol`/`-param`）、`add_pulseNumber`（`withpn.tim`）、
  `storeTNDM`（`tndm_offset.txt`/`tndm.tim`）、`flagOutliers`（两遍离群检测、
  可选临时删除+宿主重拟合、写标记 TIM）、`autoDM`（`DMMODEL`/`DMOFF` 网格 par）、
  `averageData`（完整逐 stride 移植：重读/重定历元/拟合/伪 TOA 迭代 + 诊断文件）、
  `angle`（脉冲星两两角距）、`fixData`（plot 1 结构函数/EFAC 表 + `fixData.tim`）、
  `stridefit2`（滑动窗口拟合写 `stridefit.out`）、`dm`（逐 stride DM 拟合写
  `dmvals.dat`）、`simulDM`（同时双频 DM 列表/可选绘图）、`grTemplate`、
  `plotMany`/`plk`/`quickplot`/`splk`（`plot_multi_residuals` 多面板/overlay
  绘制、参考常见轴码与 `.res` 输出；plk/quickplot/splk 支持 PGPLOT 键鼠交互
  循环、参数/拟合/误差编辑宿主回调、`-keys` 脚本与 `-record/-replay` 回放；
  `-gr` 参考式参数在 CLI11 前拆分转发）。CLI 用 `--list-plugins` 列出，
  `--plugin NAME|PATH` 在输出完成后运行（可重复）；`-gr/-gr2` 将上述图形插件名
  映射为内置插件；插件参数经 `--plugin-arg` 或兼容旗标 `-s`/`-file`/`-outfile`
  传入 `host->argc/argv`。
- TEMPO2 的 `.t2` 插件不兼容其 `pulsar*` ABI：发现时明确告警跳过；需要时通过
  独立进程调用 legacy `tempo2` 或把插件源码迁移到 L1/L4。
- 当前 L4 仅覆盖**分析/输出插件**；参数/延迟/拟合列等物理扩展仍走 L1 注册表
  （若未来开放，采用值级回调 ABI，不暴露内部结构体）或编译期插件。

TEMPO2 插件迁移路线：general2 / exportres / matrix / add_pulseNumber /
storeTNDM → 已作为内置插件落地（DEVIATIONS #63/#64）；flagOutliers / autoDM /
averageData（完整）→ 第三批落地（DEVIATIONS #65/#66，宿主提供重拟合/写 par/
autoDM/averageData stride/多 flag TIM 编辑/批处理回调，Python 绑定也可调用）；
angle/fixData(plot1)/grTemplate/plotMany/plk/quickplot/splk → 第四批落地
（DEVIATIONS #66/#67/#71，plk/quickplot/splk 支持完整核心交互、宿主参数/拟合/
误差编辑与录制回放）；stridefit2 / dm / simulDM → 后续批次（#68/#69/#70）；
efacEquad / glitch / calcDMe / addRed / simRedNoise / fake / 谱与协方差族 /
GW 探测族等待后续批次（部分计算核心已有库 API，可包装为内置插件或 C ABI）；
plk/quickplot 高级键（相位跳变/高亮/FITWAVES/外部 profile/区域导出等）与
splug→Session 选择器待后续。
作者指南见 [PLUGINS.md](PLUGINS.md)。

放弃 TEMPO2 dlopen ABI 的理由一句话：其历史效果是把上帝对象焊死在 API 上；本项目
的扩展点设计目标相反——**扩展不影响核心结构**。

---

## 附：与 Phasotron 共享的约定清单

- 日志宏/错误宏的形态与实现直接移植（改前缀）。
- CMake presets、警告集、vendored spdlog 版本保持同步。
- 公共头零三方依赖；`src/internal/` 不安装。
- 文档先行：设计、偏差记录（DEVIATIONS）、术语表（GLOSSARY）持续维护。
