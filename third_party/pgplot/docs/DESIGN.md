# PGPLOT C11 重写设计方案

> 源码：`pgplot-autotool 5.2.2-9`（Tim Pearson PGPLOT 5.2.2 的 autotools 移植版）
> 目标：纯 C11 重写，API 双兼容（C 绑定 `cpg*` + Fortran ABI `pg*_`），CMake 管理，全部设备驱动
> 新仓库：`astronomy-software-hub/pgplot/`（本目录）

---

## 1. 现状全景（源码调查结论）

### 1.1 规模与构成

| 部分 | 内容 | 规模 |
|---|---|---|
| `src/` | 141 个 `pg*.f`（公开 API）+ 98 个 `gr*.f`（GRPCKG 内部层）+ 2 个 `.inc` 公共块 | 239 文件 / 16,867 行 |
| `sys/` | 系统层薄包装（getenv/终端/日期/用户名/文件 IO） | 9 个 .f + 6 个 .c |
| `drivers/` | 14 个 C 驱动/支撑（~19,759 行）+ 约 35 个 Fortran 驱动 + 4 个 widget 子目录 | ~35,000 行 |
| `pgdispd/` | `pgdisp` 独立 X 显示服务器（/XDISP 设备对端） | ~4,612 行 C |
| `cpg/` | `pgbind.c` 生成器（1702 行）→ 构建期生成 cpgplot.c/h | 110 个 C 绑定函数 |
| `fonts/` | `grfont.txt`（Hershey 笔画，557KB）+ `pgpack.f` → `grfont.dat`（~66KB） | — |
| `examples/` | `pgdemo1~17.f` + `cpgdemo.c` | 回归测试素材 |

### 1.2 分层架构（调用自上而下）

```
用户程序 (Fortran: CALL PGLINE   /   C: cpgline())
   │                          │
   │ pgline_ (gfortran ABI)   │ cpgline (BSD 模板: 值传递+尾部隐藏长度)
   ▼                          ▼
┌─────────────────────────────────────┐
│ PGPLOT 高层 pg*.f (141 例程)         │  状态: /PGPLT1/,/PGPLT2/ (pgplot.inc)
│ 窗口/视口/坐标变换/缓冲/标注/图元API   │
├─────────────────────────────────────┤
│ GRPCKG 内部层 gr*.f (98 例程)        │  状态: /GRCM00/,/GRCM01/ (grpckg1.inc)
│ 设备表(8台)/裁剪/虚线/文本引擎/图像   │
├─────────────────────────────────────┤
│ GREXEC(IDEV, IFUNC, ...) 生成跳转表  │  驱动协议: 31 个操作码
├─────────────────────────────────────┤
│ XXDRIV(IFUNC,RBUF,NBUF,CHR,LCHR)    │  每驱动单一入口
│ Fortran 驱动(psdriv 等 ~35 个)      │  C 驱动(xwdriv/cgdriv/pndriv 等)
└─────────────────────────────────────┘
   sys/ 层: GRGENV/GRDATE/GRUSER/GRTTER... (全部系统依赖隔离在此)
   字体: /GRSYMB/ ← grfont.dat (Hershey 折线, INDEX(3000)+BUFFER(27000×int16))
```

### 1.3 对重写有利的调查结论

- **状态完全可枚举**：仅 4 个命名 COMMON 块 + 2 个字体块，两个 `.inc` 文件即全部状态定义。
- **驱动接口单一**：所有驱动走同一 30 操作码协议（`*DRIV(IFUNC, RBUF, NBUF, CHR, LCHR[, MODE])`），无其他耦合点。
- **src/ 无预处理指令、无 Hollerith、无算术 IF**，仅 1 处 ENTRY（pgsave/pgunsa）、3 处计算 GOTO、2 处 FORMAT；系统依赖已隔离在 sys/。
- `src/*.f` 本身干净，重写时 1:1 文件映射（pgline.f → pgline.c）可保持可追溯性。

### 1.4 难点清单（重写工作量所在）

| 难点 | 位置 | 对策（§4 详述） |
|---|---|---|
| 全库无 IMPLICIT NONE，变量靠隐式类型 | 全部 .f | 逐文件人工定型 + gfortran `-fimplicit-none` 辅助枚举未声明变量 |
| `CHARACTER*(*)` 固长空格填充语义、`(1:L)` 子串运算 ~179 处 | 全部 | 统一 fstr 辅助函数族 |
| 大 DATA 表：grsymk 304×4 字体映射、grdat2 130 条旧字符集、pgtbox 10 条等 23 文件 | src/ | 脚本辅助导出为 C 数组 |
| pgtbox.f 1450 行（天文时间轴 + 7 个支撑例程） | src/ | 最后翻译，golden 对照 |
| grfont.dat 为 Fortran unformatted 格式 | fonts/ | 改为内嵌 C 数组（构建期生成） |
| 4 个构建期生成物：grexec.f / grgfil.f / cpgplot.c,h / grfont.dat | — | CMake 自定义命令 / 配置头 / 手写层 替代 |
| xwdriv.c 4448 行 + pgxwin.c 5122 行 + 两个 X 服务器进程 | drivers/ | 原样现代化移植，交互行为人工验证 |

---

## 2. 设计目标与原则

1. **API 双兼容**（已确认）：
   - **C API**：`cpgplot.h` 的 110 个 `cpg*` 函数，签名与语义和原版 pgbind 产物完全一致；
   - **Fortran ABI**：导出 gfortran 约定的 `pgbegin_`/`pgline_`/… 符号，现有 Fortran 程序**不改动一行**即可链接新库。
2. **行为兼容优先于代码美观**：翻译时保持原算法结构、变量命名与求值顺序；数值用 `float`（对应 Fortran REAL*4）而非 `double`，保证输出与原版逐位/逐像素可比。
3. **正式化隐式契约**：驱动协议（原为生成代码 + 注释）升级为显式 `pg_driver` 函数表；无头文件 ABI 变为 `pgplot/driver.h`。
4. **消除构建期代码生成**：grexec 跳转表 → 静态注册表；grgfil 路径硬编码 → CMake 配置头；pgbind 生成 → 手写 cpg 层；grfont.dat → 构建期生成内嵌数组（保留文件加载支持 `PGPLOT_FONT`）。
5. **可验证**：每个阶段以原版 golden 输出对照为验收门（§6）。

---

## 3. 新仓库架构

### 3.1 目录结构

```
pgplot/
├── CMakeLists.txt              # 顶层：选项、依赖探测、全局目标
├── cmake/                      # 辅助模块（驱动注册宏、pkg-config 生成）
├── pkgconfig/                  # pgplot.pc.in / cpgplot.pc.in 模板
├── cmake/
│   └── pgplot_config.h.in      # configure_file 模板（默认路径/驱动开关/版本）
├── include/pgplot/
│   ├── cpgplot.h               # 兼容头（110 个 cpg* 原型，与原版逐签名一致）
│   ├── pgplot.h                # 新头：Fortran ABI 声明（供混合编程参考）
│   └── driver.h                # 驱动协议正式化（枚举操作码 + pg_driver 结构）
├── src/
│   ├── pgstr.{h,c}             # Fortran CHARACTER 语义辅助（grtrim/grtoup/gritoc/grctoi 移植）✔ P1
│   ├── pgsys.{h,c}             # GRGENV/GRWARN/GRGMSG/GRGFIL（原 sys 层 + 路径查找）✔ P1
│   ├── font/                   # 字体子系统：pgfont.c 加载 + grsyxd/grsymk/grsyds 解码映射转义（P4）
│   │                           #   + pgpack.c 打包工具 + grfont.txt（构建期生成内嵌数据，✔ P1）
│   ├── state/                  # grpckg1.inc/pgplot.inc → 状态结构体 + 全局单例（P2）
│   ├── grpckg/                 # gr*.c 98 个内部例程（1:1 映射原文件）（P2~P5）
│   ├── pg/                     # pg*.c 141 个公开例程（1:1 映射原文件）（P2~P5）
│   ├── fabi/                   # Fortran ABI 兼容层（pg*_ 符号 → 内部调用）（P8 收口）
│   ├── sys/                    # GRDATE/GRUSER/终端 IO（原 sys/ 剩余部分的 C11 化）
│   └── drivers/                # 驱动源码（编入 libpgplot）
│       ├── registry.c          # 驱动注册表（替代生成 grexec.f；按原版顺序编号）✔ P1 空表
│       ├── null/ ps/ png/ gif/ ppm/ wd/ cgm/ latex/ qms/ tek/ vt/ hpgl/ 打印机族.../
│       ├── sdl/                # 新增 /SDL 统一窗口驱动（Linux+macOS+Windows，见 §4.9）
│       ├── xw/                 # xwdriv + pgxwin（X11 窗口，Linux 可选回退 / macOS 需 XQuartz）
│       ├── xdisp/              # x2driv + figdisp_comm
│       ├── widget/             # xmotif/xathena/xtk/ptk（可选库）
│       └── servers/            # pgxwin_server、(pgdisp → 顶层独立目标)
│   ├── cpg/                    # cpgplot.c 110 个 C 绑定（手写，编入 libpgplot，见 §3.2）
├── data/rgb.txt                # 738 行颜色名库 ✔ P1
├── examples/                   # pgdemo1~17 的 C 版 + cpgdemo + demo runner 脚本
└── tests/                      # 单元测试（✔ P1：fstr/font）+ golden 对照工具、符号表检查
```

### 3.2 库的产出（与原版链接方式兼容）

| 产物 | 说明 |
|---|---|
| `libpgplot.so/.a` | 全部核心 + 驱动；导出全部 `pg*_`、`gr*_`（含内部，与原版一致）|
| `libcpgplot.so`（符号链接）| 110 个 `cpg*` 包装已编入 `libpgplot`；安装时创建 `libcpgplot.so → libpgplot.so.0` 兼容链接，旧式 `-lcpgplot -lpgplot` 构建脚本无需修改 |
| `pgxwin_server` | /xw 持久窗口服务器 |
| `pgdisp` | /XDISP 服务器（X11 可用时）|
| `grfont.dat` `rgb.txt` | 数据文件，装到 `CMAKE_INSTALL_LIBEXECDIR/pgplot/`（对齐原版 libexecdir 约定）|
| `pgplot.pc` `cpgplot.pc` | pkg-config 模板由 CMake 生成（不再含 FLIBS——无 Fortran 是重写的红利）|
| widget 库（可选）| `libXmPgplot` / `libXaPgplot` / `libtkpgplot` / `libptkpgplot`，沿用"stub 覆盖"链接模型 |

---

## 4. 关键技术点分析

### 4.1 API 兼容层设计（核心决策）

**（a）C 绑定 `cpg*`：手写，不用生成器。**
原版 `cpgplot.c/h` 由 pgbind 从 `C%` 注释生成，规则完全机械（bsd 模板）。重写时以**原版构建产物为规范文本**（P0 基线构建会产出 cpgplot.c/h），逐函数手写等价实现。必须保真的 4 条语义契约：

1. 输入字符串：`const char *` 按 C 字符串取 `strlen` 为长度，调用后追加尾部长度参数；
2. 输出字符串：约定 `_length` 后缀参数传入缓冲容量，写回后补 `'\0'`（原版 `pgbind.c:1167` 行为）；
3. LOGICAL：入参 `int → 1/0` 归一化，出参回写 `1/0`（不透传任意值）；
4. `cpgbeg/cpgopen` 返回 `int` 状态码。

**（b）Fortran ABI 层：gfortran 约定（已实测确认，探针见 §6.4）。**
导出小写+尾下划线符号（`pgline_`），全参数引用传递，`CHARACTER` 参数在参数表**末尾追加隐藏长度**。本机 gfortran 12.3 实测结论：
- 隐藏长度为 **4 字节 `int`**，按 CHARACTER 参数出现顺序逐一追加在参数表末尾；
- LOGICAL*4 的 `.TRUE.` 实测传值为 `1`；
- C 侧签名形如 `void pgline_(int *n, float *x, float *y, char *label, int len_label)`。

**（c）符号策略**：翻译后的内部函数直接命名为原符号（`grclip_`、`grtext_`…），既保持 1:1 溯源，又天然满足"少数遗留代码直接 CALL GR* 内部例程"的极端兼容场景。`nm` 对照原版 `libpgplot.a` 导出表作为验收项。

**（d）不重载现代 C API**：本次不新增第三种 API（已确认仅双兼容），`pgplot.h` 仅作 Fortran ABI 的声明参考。

### 4.2 Fortran → C11 语义翻译规则表

| Fortran 构造 | 出现处 | C11 映射 |
|---|---|---|
| REAL（隐式/显式）| 全库 | `float`（**禁止升为 double**，保证 golden 逐位可比）|
| INTEGER | 全库 | `int`（32 位）|
| `CHARACTER*(N)` 赋值/比较 | ~141 行声明、179 处子串 | `char[N]` + fstr 辅助族：`fstr_assign(dst,n,src,len)`（空格填充）、`fstr_len(s,n)`（去尾空格长度=grtrim 语义）、`fstr_eq` |
| COMMON /GRCM00//GRCM01/ | grpckg1.inc（67 文件引用）| `struct grpckg_state`（字段名保持原大写缩写→小写），单实例全局 |
| COMMON /PGPLT1//PGPLT2/ | pgplot.inc（61 文件引用）| `struct pgplot_state` |
| COMMON /GRSYMB/ | 字体 | `struct pg_font { int nc1,nc2; int32 index[3000]; int16 buffer[27000]; }` |
| DATA 初始化/SAVE 惰性初始化（grinit）| 23 文件 | `static const` 数组 / `static bool initialized` |
| grsymk 304×4、grdat2 130 条大表 | 2 文件 | 写一次性 Fortran dump 程序（基线编译器）导出数值 → 生成 C 数组源码，人工核对首尾 |
| EQUIVALENCE（grdot1 缓冲复用、grdat2 别名）| 2 文件 | union 或显式 `(int*)&charbuf` 转换 + 注释 |
| ENTRY PGUNSA（pgsave.f）| 1 处 | 两个独立函数 |
| 计算 GOTO | src 3 处 | switch/if 链 |
| FORMAT（grfao.f）| 2 处 | 手写格式化（`%` 整数/实数替换 + `#` 通配逻辑，30 行内）|
| `STOP`（grquit）| 1 处 | `exit(0)`（保持原版"结束进程"语义）|
| 隐式调用约定（无原型）| gr* 之间 | 每文件头 `#include "grpckg.h"` 内部原型头（翻译时顺带类型检查，不影响 ABI）|

**辅助手段**：对每个待译 .f 用 `gfortran -c -fimplicit-none -std=legacy -fsyntax-only` 跑一遍，编译错误即"未声明变量清单"，作为该文件的定型 checklist。

### 4.3 驱动接口正式化

原版 ABI（无头文件、注释即文档）：

```fortran
SUBROUTINE XXDRIV(IFUNC, RBUF, NBUF, CHR, LCHR [, MODE])
```

重写为显式协议头 `include/pgplot/driver.h`：

```c
/* 操作码枚举（语义取自 psdriv.f:221-882 注释段）*/
enum {
  PG_DRV_COUNT   = 0,  /* 返回注册驱动总数 */
  PG_DRV_DEVNAME = 1,  /* "PS    (PostScript file, landscape)" */
  PG_DRV_PHYSICAL= 2,  /* 物理范围 + 颜色索引范围 */
  PG_DRV_RESOLUTION = 3, PG_DRV_CAPABILITIES = 4, /* 12 字符能力串，第 12 位 'T' = 原生文字 */
  PG_DRV_FNAME   = 5,  PG_DRV_SIZE = 6,  PG_DRV_MISC = 7,
  PG_DRV_OPEN    = 9,  PG_DRV_CLOSE = 10, PG_DRV_BEGIN = 11,
  PG_DRV_DRAWLINE= 12, PG_DRV_DRAWPOINT = 13, PG_DRV_END = 14,
  PG_DRV_SETCOLOR = 15, PG_DRV_FLUSH = 16, PG_DRV_CURSOR = 17,
  PG_DRV_ERASE   = 18, PG_DRV_LINEWIDTH = 19, PG_DRV_POLYFILL = 20,
  PG_DRV_SETCREP = 21, PG_DRV_PADJUST = 22, PG_DRV_ESCAPE = 23,
  PG_DRV_RECTFILL = 24, PG_DRV_PIXEL = 26, PG_DRV_MARKER = 28,
  PG_DRV_QCREP   = 29, PG_DRV_TEXTGLYPH = 31, /* 原文字形：绘制/度量并回传字宽 */
};

typedef int (*pg_driver_fn)(int opcode, float *rbuf, int *nbuf,
                            char *chr, int *lchr, int chr_len, int mode);

typedef struct {
  const char  *devnames[4];  /* 变体设备名，如 {"PS","CPS","VPS","VCPS"} */
  pg_driver_fn fn;
} pg_driver;
```

- `drivers/registry.c` 静态数组按**原版 BUILT_DRIVERS 顺序**排列（设备编号是 `PGQDT/GRQDT` 的可见行为，必须一致）；
- 核心侧唯一的驱动调用门 = 原 GREXEC 逻辑（参数打包、`chr` 空格填充）搬进 `pgplot_driver_call(idev, ...)`；
- 每个 C 驱动移植时保持"单函数 + switch(opcode)"结构不变，仅把计算 GOTO 换 switch、隐式约定换显式签名——**驱动内部算法零改动**，降低行为偏差风险。

### 4.4 字体子系统

- **内嵌为主**：构建期用 `src/font/pgpack.c`（pgpack.f 的 C 版）把 `grfont.txt` 打包为 `src/font/grfont_data.c`（`const int16 buffer[27000]` + `const int32 index[3000]`），编入库——零运行时文件依赖，且天然解决原版 Fortran unformatted 的字节序问题；
- **保留文件覆盖**：`PGPLOT_FONT` 环境变量仍有效，支持加载自定义 `grfont.dat`（自描述格式：magic + 计数 + 数组，自带字节序处理）；
- 查找顺序保持原版语义：`PGPLOT_FONT` → `PGPLOT_DIR` → 编译期默认路径（`pgplot_config.h` 中 `PGPLOT_DEFAULT_DATA_DIR` = `CMAKE_INSTALL_FULL_LIBEXECDIR/pgplot`）；字体缺失**不致命**（原版行为：全部符号视为空白）。
- **可选原生文字（新增）**：`PGPLOT_NATIVE_TEXT=1` 且驱动能力串第 12 位为 `'T'` 时，GRTEXT/GRLEN/GRQTXT 通过操作码 31 把每个可打印 ASCII 字符交给驱动；PDF/PS 用标准 14 字体绘制并回传 advance/ascender/descender，核心据此排版对齐；不支持的驱动或字符（希腊字母、标记等）逐字回退 Hershey。默认关闭，保证与原版行为一致。

### 4.5 运行时环境兼容矩阵

必须原样保留的行为（调查已枚举全部调用点）：

| 机制 | 保留内容 |
|---|---|
| 环境变量 | `PGPLOT_FONT/DIR/RGB/DEV/TYPE/BUFFER/BACKGROUND/FOREGROUND/ENVOPT/DEBUG/IDENT` + 各驱动私有变量（PS_*/PNG_*/GIF_*/XW*…）+ 新增 `PGPLOT_NATIVE_TEXT`（可选原生文字）|
| 设备交互 | `PGOPEN('?')` 交互提示 + `PGLDEV` 设备清单（终端读入逻辑在 sys 层重写）|
| 文件查找 | GRGFIL 四级顺序：专用 env → `$PGPLOT_DIR/名` → `$PGPLOT_DIR//名` → 默认目录 |
| rgb.txt | 738 行颜色名库，`PGSCRN` 读取逻辑不变 |

### 4.6 依赖矩阵与无依赖构建

| 组件 | 依赖 | 去依赖策略 |
|---|---|---|
| 核心（src/+sys/ 翻译）| 仅 libc + libm | 天然零依赖；原版的 libgfortran 运行时依赖随 C11 重写消失 |
| PS/NULL/CGM/LaTeX/QMS/PGMF/打印机族 | 无 | — |
| GIF | 无 | 原版自带 LZW 实现，不用 giflib |
| PPM/WD | 无 | — |
| TEK4010/VT125/NEXT | termios/socket | POSIX 标准接口，非外部库 |
| PNG | libpng + zlib | `PGPLOT_PNG_BUNDLED=ON` 捆绑 miniz（单文件公有领域）；或零压缩 PNG 编码器（stored deflate 块，百行级，文件大 3~5 倍）|
| X11 族（xwdriv/pgxwin_server/x2driv/pgdisp）| Xlib | 可选回退：Linux 原生 / macOS 需 XQuartz（非原生，不推荐）|
| **统一窗口驱动 /SDL（新增）**| SDL2（Linux+macOS+Windows 一个包）| **一套代码三平台原生窗口**（macOS 底层即 Cocoa，无 XQuartz）；CMake 探测不到自动剔除（§4.9）|
| widget 驱动 | Xlib + Xm/Xaw3d/Tk | 可选库，探测失败自动剔除（同原版行为）|

结论：**裸环境（libc/libm）默认即可编出核心 + 绝大多数输出设备**；交互窗口首选统一 SDL2 驱动（唯一常规外部依赖，两平台同构），X11 族保留为 Linux 可选回退。

### 4.7 CMake 工程设计

```cmake
# 顶层选项（默认值尽可能自动探测）
option(PGPLOT_BUILD_SHARED   "构建动态库" ON)
option(PGPLOT_BUILD_STATIC   "构建静态库" ON)
option(PGPLOT_FORTRAN_ABI    "导出 pg*/gr* Fortran ABI 符号" ON)
option(PPLOT_WITH_X11  "XWINDOW/XSERVE/XDISP 驱动 + pgxwin_server + pgdisp" ON)  # find_package(X11)
option(PGPLOT_WITH_PNG "PNG/TPNG 驱动" ON)        # find_package(PNG)；找不到时自动回退捆绑 miniz
option(PGPLOT_WITH_MOTIF  "XMOTIF widget 库" OFF) # find_package(Motif)
option(PGPLOT_WITH_ATHENA "XATHENA widget 库(Xaw3d)" OFF)
option(PGPLOT_WITH_TK     "XTK/XRV widget 库" OFF)   # 原版也默认禁用
option(PGPLOT_WITH_PTK    "PTK widget 库" OFF)
option(PGPLOT_BUILD_SERVERS  "pgxwin_server/pgdisp" 自动)
option(PGPLOT_BUILD_EXAMPLES "示例与回归" ON)

# 关键机制
configure_file(cmake/pgplot_config.h.in pgplot_config.h @ONLY)  # 版本号/默认数据路径/驱动开关
add_subdirectory(fonts)   # 产出 grfont_data.c（自定义命令）+ grfont.dat（安装件）
add_subdirectory(drivers) # 每驱动一个 OBJECT 库 → registry.c 汇总 → libpgplot
│   # cpg* 编入 libpgplot；安装期创建 libcpgplot.so 兼容符号链接
# pkg-config：configure_file(pgplot.pc.in) —— 不再含 FLIBS
# CTest：pgdemo1~17 × {null,ps,png} 三设备 golden 对比
```

驱动可用性探测逻辑对齐原版 configure.ac（X11 头齐全→xw；libpng→png；termios→tek/vt；Xm/Xaw3d→widget 库），探测失败的驱动**自动剔除且编号重排**——注意：这会使设备编号与全量构建不同（原版行为相同，编号本就依赖配置，兼容性以"同配置同编号"为准）。

### 4.8 数值与行为一致性

- 全部 `float`/`int32` 与原版 REAL*4/INTEGER*4 对齐；禁止随意把算法改写为 double 或重排运算顺序（golden 逐位对比依赖此纪律）；
- 输出文件中的易变字段（PS 创建日期等）在比较脚本中归一化；
- 光标类交互（PGBAND/PGCURS/X11 事件）无法像素级 golden，采用"手动验证清单 + 事件注入单测（XTest 或合成事件可选）"，标注为 best-effort。

### 4.9 跨平台统一窗口驱动（SDL2）与平台策略

目标：一份窗口驱动代码同时支持 Linux / macOS（/Windows 白送），macOS 不依赖 XQuartz。

| 平台 | 窗口路径 | 依赖 | 备注 |
|---|---|---|---|
| 首选 | **/SDL（新增统一驱动）** | SDL2（apt/brew 即装）| macOS 底层即 Cocoa 窗口，Linux 走 X11/Wayland(SDL2 后端)，Windows 白送 |
| 回退 | /XWINDOW、/XSERVE、/XDISP、pgxwin_server | Xlib | Linux 原生可用；macOS 需 XQuartz，不推荐；为 widget 驱动生态保留 |

**/SDL 驱动设计要点**（新驱动，注册表追加在原版设备之后，避免扰乱原设备编号）：

- 渲染模型：离屏 SDL_Surface/软件位图（与 WD/PPM 驱动同一光栅思路）→ `SDL_Texture` 贴图呈现；线条/字形仍由核心 GRPCKG 光栅化后逐点下发（op13/op20），**驱动内不自绘矢量**，保证与文件输出同一套光栅语义；
- 事件模型：PGPLOT 同步模型 → PGCURS/PGBAND 内跑局部 `SDL_PollEvent` 泵（支持橡皮筋 band），PGUPDT 触发 `SDL_RenderPresent`；
- 窗口生命周期：每设备连接一个 `SDL_Window`；不移植 pgxwin_server 的跨进程持久窗口（X11 专有机制，保留在 X11 路径）；
- 尺寸/缩放：窗口 resize → 位图重分配 + 重放（与 xwdriv expose 逻辑语义一致）；
- 依赖管理：`find_package(SDL2)`，失败则自动剔除并保留 X11/无头路径；`PGPLOT_WITH_SDL=ON` 默认探测。

**平台矩阵**：Linux = 全驱动；macOS = 除 X11 族外全部 + /SDL；CI 矩阵 ubuntu-latest + macos-latest（无显示服务器 → 窗口驱动编译级验证 + 无头 golden 子集）；Fortran ABI 探针进两平台 CI。CMake 约定：`GNUInstallDirs`；`_POSIX_C_SOURCE`/`_DEFAULT_SOURCE` 注入；SOVERSION 两平台一致；macOS 无需 `enable_language(OBJC)`（SDL 方案无 ObjC 代码）。

---

## 5. 实施计划（分阶段，每阶段有验收门）

| 阶段 | 内容 | 验收门 |
|---|---|---|
| **P0 基线**（**已完成**）| 原版 gfortran 构建成功（libpgplot/libcpgplot/pgxwin_server/grfont.dat）；pgdemo1~4、6~17 + cpgdemo × {/ps,/png} golden 已生成（PNG 共 46 文件，多页 demo 每页一文件；/null 以退出码为 golden）；**pgdemo5 为光标交互 demo，无头不可运行，列入 P6 人工验证**；PS 易变字段确定：`%%For:`（用户名）与 `%%CreationDate:`；规范文本已导出：生成的 cpgplot.c(835 行)/h(125 行)、grexec.f(122 行)、导出符号表 371 个（201 pg* + 170 gr*）| 原版可复现构建 ✓ |
| **P1 骨架**（**已完成**）| CMake 顶层+选项探测+配置头+安装布局+pkg-config；`pgstr`/`pgsys` 层移植（grtrim/grtoup/gritoc/grctoi/grgenv/grwarn/grgmsg/grgfil 逐行保真）；`driver.h` 协议正式化+空注册表；`pgpack.c`（修复两处 FORMAT `7(2X,2I4)` 字段解析错位）→ 内嵌字体 + 自描述 grfont.dat；`grsy00_` 加载（内嵌优先、env 覆盖、降级回退）；2 个 CTest 单元测试 | 空库可编译/安装 ✓；**字体数据保真验证：INDEX 数组与原版逐项一致、BUFFER 有效区（前 26732 字）逐字一致**（原版尾部未初始化残留改为 0，属有意改进）✓；CTest 2/2 通过 ✓ |
| **P2 状态层+查询设置类**（**已完成**）| pgplot.inc/grpckg1.inc → `pgstate.h`（大写访问宏复刻 Fortran 变量名，1 基索引由宏消化）；~60 个例程移植：grpckg 层（grinit/gropen/grpars/grdtyp/grexec 门/grslct/grclos/grterm/grbpic/grepic/grpage/gretxt/grprom/grqcap/grarea/grsetc/grchsz/grsize/grtrn0/grtran/grqtyp/grqcol/grsci/grqci/grslw/grqlw/grsls/grqls/grsfnt/grqfnt/grscr/grsets/grfao/grskpb/grqdev/grqdt）+ pg 层（pginit/pgnoto/pgopen/pgbeg/pgbegin/pgend/pgclos/pgslct/pgask/pgbbuf/pgebuf/pgupdt/pgpage/pgpanl/pgpap/pgsubp/pgsvp/pgvsiz/pgvstd/pgswin/pgvw/pgsch + 12 个 set + 14 个 query + pgscrn/pgqinf/pgqdt/pgqndt）+ sys 层（gruser/grdate/grgcom/grtter）+ NULL 驱动 | **双库对照验收（tests/test_pg.c + run_pg_match.sh）：同一脚本会话分别链接新库与原版 Fortran 库，输出逐字节一致**（归一化仅 3 类已知差异：设备数 51→1、槽 1 身份——驱动集随移植进度变化，与原版 configure 行为一致；原版缺字体警告——内嵌字体为有意改进）✓ CTest 3/3 ✓ |
| **P3 变换与图元**（**已完成**）| 22 个 grpckg 例程（grmova/grlina/grmovr/grlinr/grlin0/grlin1/grlin2/grlin3/grclip/grclpl/grtxy0/grvct0/grvect/grfa/grpocl/grdot0/grdot1/grrec0/grrect/grmker/grsyxd/grsymk+304×4 映射表脚本生成）+ 9 个 pg 例程（pgline/pgmove/pgdraw/pgpt/pgpt1/pgpoly/pghtch/pgrect/pgeras，GRMKER 自 P4 提前）| **双库对照扩展绘图序列 + PGPLOT_DEBUG 逐操作码计数对比：op12=168/op13=6/op16=18/op20=5/op24=2/op28=4 全部一致** ✓；期间修复两个截断读取导致的移植缺失（pgpap 尾 4 行、pgpage 尾 3 行——教训：批量读取必须核对文件尾）✓ |
| **P4 文本引擎+PS 驱动**（**已完成**）| 文本引擎：grsyds（转义解析）/grtext（笔画渲染）/grlen（测宽，保留原版 0.6 缩放不一致）/grqtxt（包围盒）；pg 层：pgtext/pgptxt/pglab/pgmtxt/pgnumb；**psdriv.c**（PSDRIV 6.6 完整移植，4 变体 PS/VPS/CPS/VCPS + GRPS02/GRPS03）；注册表 NULL+PS×4 槽 | **golden PS 文件双库对照通过**：同一脚本会话在 /ps 出图，归一化后逐字节一致（含四字体文本笔画、转义序列、背景框、旋转对齐文本、pgnumb 8 种数字格式、六向 pgmtxt、pglab、PS 字体标记 /M0~M5、BoundingBox）✓；修复：gruser 漏设长度、snprintf %% 折叠（3 处）、grexec MODE 推导 off-by-one、ref 库缺字体致字形退化（对照脚本为其指定基线 grfont.dat）✓ |
| **P5 图像与高层 API**（进行中）| ~~pgbox/pgenv/pgerr*/pghist/hi2d/circ/arro/bin/vect/fun*/iden/ldev/save/scrl/shls/qcr/axlg/tick/qcs/len/npl/wnad~~ ✅ 批次 A；~~pgtbox(1450 行)~~ ✅ 批次 B；剩余：cont 族/gray-imag-ctab-wedg/像素仿真族/PNG 驱动 | **demo 门已打通**：pgdemo1.f 可用 gfortran 链接新库完整运行（exit 0，14 页），PGPLOT_DEBUG 计数与原版接近（op12 19342 vs 16813 等待隔离）；qdev 差异=槽位数（归一化类）|
| **P6 窗口驱动**（光标已完成 2026-12-08）| **新增 /SDL 统一驱动（Linux+macOS，见 §4.9）**；X11 族（xwdriv+pgxwin+pgxwin_server）作为 Linux 可选回退移植 | /SDL：窗口显示/缩放/光标人工验证（两平台）+ /null 对照；X11 回退：同清单（Linux）。**GRCURS/PGBAND 与 XW/SDL opcode 17 已实现，pazi 实机验证 ✓** |
| **P7 其余驱动** | GIF/PPM/WD/CGM/LaTeX/QMS/打印机族/TEK4010/VT125/NEXT…（按原版驱动清单逐个） | 各驱动冒烟测试（可验证者做 golden）|
| **P8 widget+服务器+收尾** | XMOTIF/XATHENA/XTK/PTK + pgdisp + cpg 层收尾 + Fortran ABI 全符号 + `nm` 对照 | 符号表零差异；pkg-config/安装布局验收 |

里程碑：P5 完成即达成"核心可用"（无头环境全功能 + C API 可用）；P6 完成即"日常可用"（X 窗口）；P8 完成=全量兼容。

## 6. 验证体系

1. **golden 对照**（主门）：`tests/rundemo.sh` 以固定 `PGPLOT_FONT/RGB` 跑 17 demo → 与基线输出做归一化字节比较（PS）与像素比较（PNG，工具 `tests/pcompare.c` 自研，libpng）；
2. **符号兼容**：`nm -g` 原版 vs 新库的 `pg*_`/`gr*_` 集合差必须为空；
3. **单元测试**（CTest）：grclip 编码、grtrim/fstr 字符串语义、pgnumb 数字格式化、字体解码（GRSYXD 对若干已知字符）、grfao 格式化；
4. **链接兼容冒烟**：用原版 cpgdemo.c 不改一行链接新库运行；ABI 探针程序（P0 已完成）：一个 Fortran 调用方 + 一个 C 桩，从运行结果与汇编双重确认了 gfortran 12 的隐藏长度传递约定（§4.1b）。

## 7. 风险与对策

| 风险 | 对策 |
|---|---|
| 隐式类型推断错误（无 IMPLICIT NONE）| gfortran `-fimplicit-none` 枚举清单 + golden 兜底 |
| 浮点求值顺序差异导致输出漂移 | 保持原表达式结构；对比失败时用二分法定位首个偏差例程 |
| gfortran ABI 细节（隐藏长度类型/LOGICAL 表示）| **已消除**：P0 探针实测确认（§4.1b）；其他 gfortran 版本入库前跑同一探针回归 |
| xwdriv/pgxwin 9000 行复杂度 | 保持结构原样移植不做重构；交互项人工验证清单 |
| 本机缺 Motif/Xaw3d/Tk/giflib | 对应目标自动禁用；widget 驱动标注"未验证"，交由 CI/GH 环境补充 |
| pgtbox 1450 行天文时间轴 | 独立排期（P5 末），针对儒略日/时间轴单独构造 golden 用例 |
| 许可证 | PGPLOT 许可为"非商业免费使用"，新库保留原版权声明并沿用同条款 |

## 8. 工作量预估

- 翻译产出约 35k~45k 行 C11；
- 机械性占比高（属性查询设置、驱动 switch、字符串处理），需人工判断的集中在：文本引擎、pgtbox、图像仿真路径、xwdriv；
- 按 P1~P8 推进，P5 前的工作可在无交互环境下完全自动验证。
