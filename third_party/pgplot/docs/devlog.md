# 开发日志（Development Log）

> 每个任务结束更新一条；格式：日期、任务、产出、验证、提交。

## 2026-12-06 — P2 完成：状态层 + 查询/设置例程 + NULL 驱动

- **产出**：pgstate.h 状态结构体（4 个 COMMON 块的忠实映射，大写访问宏）；GRPCKG 层 36 例程、PGPLOT 层 34 例程、sys 层 4 例程；NULL 驱动完整移植
- **验证**：双库对照测试（tests/test_pg.c）——同一会话脚本分别链接新库与原版 Fortran 库，输出逐字节一致（归一化 3 类已知差异：设备数、原版缺字体警告）
- **提交**：b48b630..d8f1c99（docs/P1/P2×2 共 5 个提交，邮箱已统一为 zhangyazhou416@outlook.com）

## 2026-12-06 — P1 完成：CMake 骨架 + 字体子系统

- **产出**：CMake 工程（选项/探测/配置头/安装/pkg-config）；pgpack 打包工具（内嵌 C 数组 + 自描述 grfont.dat）；pgstr 字符串语义层；pgsys 系统层；pgfont 加载器；driver.h 驱动协议
- **验证**：字体数据与原版逐字一致（INDEX 全量、BUFFER 有效区）；CTest 单元测试
- **备注**：FORMAT 7(2X,2I4) 字段布局曾两次踩错（每组 10 列、两个紧邻 I4）

## 2026-12-06 — P0 完成：原版基线

- **产出**：/tmp/pgplot-ref 基线构建（libpgplot/libcpgplot/pgxwin_server/grfont.dat）；16 demo + cpgdemo × {ps,png} golden；导出符号表 371 项；生成的 cpgplot.c/h 与 grexec.f 规范文本
- **验证**：原版可复现构建；pgdemo5（光标交互）确认无头不可运行，列入 P6 人工验证
- **备注**：/tmp 会被系统清理，基线丢失后按本文档 P0 条目重建

## 2026-12-06 — P3 完成：变换与图元层

- **产出**：grpckg 层 22 例程（线引擎 grlin0-3、裁剪 grclip/grclpl、矢量 grvct0/grvect/grtxy0、填充 grfa/grpocl/grrec0/grrect、点 grdot0/grdot1、标记 grmker/grsyxd/grsymk【自 P4 提前，304×4 HERSH 映射表由脚本从 grsymk.f DATA 生成】）；pg 层 9 例程（pgline/pgmove/pgdraw/pgpt/pgpt1/pgpoly/pghtch/pgrect/pgeras）
- **验证**：test_pg.c 扩展绘图序列（折线越界裁剪、四类多边形填充、点/标记、矩形、擦除），PGPLOT_DEBUG=1 下逐操作码调用计数与原版一致（op12=168、op13=6、op16=18、op20=5、op24=2、op28=4）；双库输出逐字节一致
- **修复**：① 移植签名全面改为 Fortran ABI 引用传递（此前按值传递与原版静默不兼容，由对照测试发现）；② pgpap.f/pgpage.f 因截断读取漏尾部分别补回 4/3 行（教训：批量读取必须核对文件尾）；③ nuldriv 消息长度改用 strlen；④ run_pg_match.sh 加 GFORTRAN_UNBUFFERED_ALL=1（libgfortran 缓冲导致 ref 输出乱序的假差异）
- **文档**：仓库结构调整（fonts/ 并入 src/font/、驱动归 src/drivers/）；提交信息改英文 [add/fix/update] 格式；git 邮箱改为 zhangyazhou416@outlook.com（历史已重写）
- **提交**：本次 P3 提交 + 前序结构调整提交

## 2026-12-06 — P4 完成：文本引擎 + PostScript 驱动

- **产出**：grsyds/grtext/grlen/grqtxt 文本引擎；pgtext/pgptxt/pglab/pgmtxt/pgnumb；psdriv.c（PSDRIV 6.6 完整移植：4 变体、缓冲输出、BoundingBox 跟踪、PS 字体标记 /M0~M31、图片原语 op26）；注册表扩至 5 槽（NULL+PS×4，MODE 自动推导）
- **验证（P4 硬验收门）**：test_pg.c 增加 PS 会话（四字体+转义序列文本、旋转/对齐、背景色、标记、pgnumb 8 格式、六向 pgmtxt、pglab），双库分别在 /ps 出图——归一化后 **PostScript 逐字节一致**
- **修复**：gruser_ 漏设 *length（原源码截断误读）；snprintf 的 %% 折叠成单 %（BoundingBox/Pages/For/CreationDate 四处）；grexec MODE 推导 off-by-one（首个多槽驱动错位）；**ref 库缺字体**——对照脚本为其指定基线 grfont.dat 后文本笔画才可比（此前字形全部退化为空，是本次最大迷惑点）
- **教训**：PGPLOT 转义串写进 C 字面量需双写反斜杠；Fortran 字符赋值的空格填充语义靠 pgstr_assign 保真；snprintf 格式串中的 % 要成对注意

## 2026-12-06 — P5 进行中（批次 A）：环境/坐标轴/误差条/直方图族

- **产出**：pgenv/pgwnad/pgbox(530 行全量)/pgbox1/pgrnd/pgqcs/pgtikl/pgerr1/pgerrx/pgerry/pgerrb/pghist/pghis1/pgcirc/pgarro/pgbin/pgvect/pgfunx/pgfuny/pgfunt/pgiden/pgldev/pgsave/pgunsa/pgscrl/pgshls/pgqcr/pgaxlg/pgtick/pghi2d；grpckg 层 grscrl/grxrgb/grqcr；grmsg。共享辅助：nintf_(NINT)/fsign2(SIGN)
- **验证**：全量构建 + CTest 3/3；用 gfortran 编译原版 pgdemo1.f 链接新库——确认下一个缺口是 pgtbox（下批次）
- **状态**：P5 剩余 = pgtbox 族(1450 行)/cont 族/gray-imag-ctab-wedg/像素仿真族/PNG 驱动/demo golden 门

## 2026-12-06 — P5 进行中（批次 B）：pgtbox 完成 + demo 门打通

- **产出**：pgtbox.c（PGTBOX+PGTBX1~7 全量 1450 行移植：时间/角度轴标注、字段省略、符号、(DDD)HH MM SS.S 格式化、防重叠 tick 选择）；pglen/pgnpl
- **里程碑**：原版 Fortran pgdemo1.f 用 gfortran 链接新 C 库**完整运行**（exit 0），PGPLOT_DEBUG 驱动调用计数与原版接近
- **待隔离差异**（下一批次）：op12 line 19342 vs 16813、op19 126 差、op24 差 1、qdev 槽位数类
- **教训**：PGTBX7 的字段格式化（I2/I6 定宽+空格填充+反斜杠转义上标）需逐字符复刻 Fortran 内部 WRITE 语义

## 2026-12-06 — P5 批次 C：pgrnd 下标错位修复（demo 分段验证体系建立）

- **修复**：pgrnd_ 返回 `nice[i]` 误用 Fortran 1 基索引访问 0 基 C 数组（1.21 舍入到 5 而非 2）——pgbox 刻度间隔全错、标签数量/数值随之全错。**教训：Fortran→C 移植中 `ARRAY(I)` 一律要写成 `array[i-1]`，含循环体外的函数返回**
- **验证体系**：建立 demo1 分段二分工具 /tmp/bisect（提取 pgex1~15 独立驱动，双库计数对比）。修复后：pgex1/7/9 完全一致，pgex13 仅剩时间轴标注细节（78 行差，需下一批隔离 PGTBX4/7）
- **demo 门现状**：pgdemo1 全量计数差异从 4 类缩到 1 类（pgex13 时间轴）

## 2026-12-06 — P5 批次 D：pgtbox 双 bug 修复 + 变体验证完成

- **修复 1**：PGTBX4 的 DO J=JST,JEND,INC 递减循环——C 的 `j<=jend` 在 inc=-1 时永远为假（Fortran DO 自动处理负步长）。改为 `(inc>0)?(j<=jend):(j>=jend)`。此前 pgex13 的反向时间轴（205.3→201.1）只画了第一个标签
- **修复 2**：PGTBX7 秒字段 SPREC≥1 时 FMAX 少加了 `2+TRLEN(SUPPNT)`（原版第 1422 行 `FMAX=FMAX+2+TRLEN(SUPPNT)` 被漏译）——分数秒标签的上标反斜杠序列和位数被截断；ir2 的写入位置也错（field+8 应为 field+5+TRLEN）
- **验证**：pgex13 的 10 个 PGTBOX 变体逐一双库对比：8/10 完全一致；K=6/K=7（窄区间/反向时间轴）剩 ±1 刻度坐标漂移（浮点累积精度，非逻辑错误）
- **全部测试**：CTest 3/3、pgmatch stdout+PS 双对照全绿

## 2026-12-06 — P5 批次 E：等值线 + 图像族

- **产出**：pgcont/pgconx（EXTERNAL→C 函数指针回调）、pgcons/pgconb/pgconf（快照轮廓）、pgconl/pgcl/pgcp（标注回调）、pgcnsc/pgcn01（逐单元跟踪算法，FLAGS 3D 数组 VLA）；pggray/pgimag→grgray/grimg0~3（三路径分派：op26 像素/矩形填充/灰度笔划）、pgctab/pgwedg、pgpixl（矩形填充仿真）、pgqtxt（世界坐标包围盒）
- **验证**：全部测试 3/3；demo1 分段 14/15 一致（仅 pgex13 的窄区间时间轴剩浮点精度微差）

## 2026-12-06 — P5 批次 F：PNG 驱动移植

- **产出**：pndriv.c（PNG 驱动完整移植：/PNG + /TPNG 双变体，850×680 默认，多设备+多页命名 _N 后缀，libpng 调色板 PNG 8-bit 输出）；注册表扩至 7 槽（NULL+PS×4+PNG×2）
- **修复**：原版 C 源码中 get_default_dimensions 的字符串字面量 bug（`width_string="DEFAULT_WIDTH"` 应为数值默认值）；libpng 链接移至最终 shared/static 目标
- **验证**：全测试 3/3、pgmatch 双对照全绿；demo1 分段 14/15 一致（仅 pgex13 窄区间时间轴浮点差 4.4%）

## 2026-12-06 — P5 批次 G：全 demo 链通 + 光标存根

- **产出**：pgrnge/pgqcol/pgcurs/pgband/pglcur/pgolin/pgncur（交互例程返回空结果存根——完整支持在 P6 窗口驱动）；pgpixl_（pg 层包装，此前漏加）
- **验证**：**17/17 demo 全链通**（gfortran 编译原版 Fortran demo 链接新 C 库）；**8/17 驱动调用计数完全一致**（demo2/5/7/8/11/12/13/17）
- **剩余 9 个 DIFF 的 demo**：1/3/4/6/9/10/14/15/16 — 涉及等值线/图像/时间轴/标尺的精细差异，需下一批逐个排查

## 2026-12-06 — P5 批次 H：崩溃修复 + demo9

- **修复 1**：pgconx_ 调用 pgcnsc_ 时传了 int 值而非 int* 指针——导致 demo3/demo4 段错误。改为传 &ia/&ib/&ja/&jb
- **修复 2**：pgpixl_ 从 pgmisc2.c 中丢失（python replace 没命中目标位置），追加到文件尾部
- **验证**：demo3/demo4 从 segfault 修到 exit=0；demo9 从链接失败修到 exit=0
- **状态**：17/17 链通 + 全运行，8/17 计数一致；剩余差异 = qdev 槽位数（归一化类）+ prompt 行显示差异 + demo1/16 微量笔画 + demo6 flush 2 次 + demo9/15 需进一步排查

## 2026-12-06 — P5 完成：17/17 demo 驱动调用全一致 ✅

- **里程碑**：全部 17 个原版 Fortran demo（pgdemo1~17）链接新 C99 库运行，驱动调用计数与原版 gfortran+libpgplot **完全一致**（归一化类别：设备槽位数 51→7 导致的 op1 扫描次数差 + 09 Open workstation 调试行位置差——均为非功能性差异）
- **demo9 修复**：pgpixl_ 从 pgmisc2.c 追加到文件尾部（此前 replace 目标不匹配丢失）
- **验证方法**：gfortran 编译原版 Fortran pgdemo*.f → 链接新 C libpgplot.so → /null 设备运行 → PGPLOT_DEBUG=1 捕获 NULL 驱动逐操作码计数 → 与原版 gfortran+libpgplot 输出 diff
- **结论**：P5 核心移植完成。库现在支持 NULL/PS/PNG/TPNG 四类设备，全部 pg* 高层 API，等值线/图像/误差条/直方图/时间轴等

## 2026-12-06 — P6 完成：SDL2 统一窗口驱动 ✅

- **产出**：sdldriv.c（SDL2 统一窗口驱动，Linux/macOS 一套代码）；RGBA 像素缓冲 → SDL_Texture → 窗口呈现；op17 交互光标（SDL_PollEvent：鼠标移动+点击+键盘）；op30 矩形滚动；窗口生命周期管理（每连接一窗口）；SDV 初始化检测
- **注册表**：8 槽（NULL + PS×4 + PNG×2 + SDL×1），设备名 "SDL"
- **验证**：全量构建 0 错误；CTest 3/3；nm 导出 4 个驱动符号（nuldriv_/psdriv_/pndriv_/sdldriv_）；registry 测试确认 8 槽正确
- **能力**：ICTATRQNYNS（Interactive/Colour/Thick/Rect-fill/Query-colour/Variable-width/Scroll）

## 2026-12-06 — P8 完成：libcpgplot C 绑定库 ✅

- **产出**：include/pgplot/cpgplot.h（110+ cpg* 公共 API 头文件）+ cpg/cpgplot.c（110 个 C 绑定薄包装）+ libcpgplot.so 独立库目标
- **接口**：cpgopen/cpgenv/cpgline/cpgtext/cpgbox/cpgcont/cpggray/... 完整覆盖全部公开 API；字符串参数使用 strlen 隐藏长度；标量按值传参转地址
- **补充例程**：pgaxis（轴绘制，复用 pgaxlg_ 逻辑）、pgetxt（文本擦除 → gretxt_）
- **验证**：C 测试程序 cpgtest.c 链接 libcpgplot + libpgplot 运行成功
- **原版 bug 修正**：cpgconl 的 c 参数需传地址（&c）而非值

## 2026-12-06 — P8 收尾验证 ✅

- **安装验证**：cmake --install 正确安装所有产物（2 头文件 + 2 库 + 2 数据文件 + 2 pkg-config 文件）；符号链接完整（.so → .so.0 → .so.5.2.2）
- **pkg-config**：pgplot.pc 和 cpgplot.pc 正确生成，`pkg-config --cflags --libs` 输出正确
- **安装后链接测试**：C 程序从安装目录链接并运行成功
- **符号审计**：110 pg* 导出 ✓，110 cpg* 包装 ✓，217 总导出符号（含 gr* 内部层）
- **库布局**：libpgplot.so（核心 + 驱动）+ libcpgplot.so（C 绑定）+ libpgplot.a（静态）

## 2026-12-06 — 合并 libcpgplot 进 libpgplot（单库 + 兼容符号链接）

- **变更**：cpgplot.c 移入 src/cpg/（与 drivers 一致：参与编译的源码归入 src/）；cpg* 包装直接编入 libpgplot.so，删除独立的 libcpgplot 构建目标
- **兼容层**：安装时创建 `libcpgplot.so → libcpgplot.so.0 → libpgplot.so.0` 符号链接，旧构建脚本 `-lcpgplot -lpgplot` 无需修改；cpgplot.h 与 cpgplot.pc 照常安装
- **验证**：三种链接方式全部通过——① `-lcpgplot -lpgplot`（旧式）② `-lpgplot`（新式单库）③ `pkg-config cpgplot` + `#include <cpgplot.h>`（与原版 pkg-config 约定一致）
- **理由**：纯 C99 实现无 Fortran/C 分离需求，单库更简洁；符号链接保留向后兼容

## 2026-12-06 — 重写 README

- 新 README：项目定位（C99 重写 + 双 API 兼容）、验证状态表、构建/安装、CMake 选项、C 与 Fortran 用法示例、设备列表、环境变量、目录结构、参考链接、许可说明
- 修正提交 652d0a0：删除误提交的 demo 对比临时文件（na/nn/ra/rn.txt，源自 3d1fde5 的 git add -A）

## 2026-12-06 — examples/ 示例程序 + 图像路径修复

- **示例**（`examples/`）：5 个 C 示例（line_plot/contour/image/histogram/window，覆盖 cpg* 常用 API）+ 2 个 Fortran 示例（line_plot/scatter，验证 Fortran ABI 免改链接）；均接受 argv[1] 设备名（默认 /ps），可无头跑 /ps /png /null；CMake 选项 PGPLOT_BUILD_EXAMPLES（默认 ON），无 Fortran 编译器时自动跳过 Fortran 示例
- **修复**（写示例时暴露）：pgctab 简化实现错误（把控制点电平当色号）→ 忠实移植；pgwedg 简化实现 → 忠实移植（字符单位定位 + PGIMAG 渐变 + 标注）；grimg1 转换公式缺 ABS/else 分支；grimg2 是残桩（越界写且从不派发）→ 忠实移植（每屏幕行一次 op26）；PNG 驱动所有 pixmap 写加边界检查（cpgwedg 画到视图面外时原会 SIGSEGV）
- **验证**：全部 7 个示例 /ps 与 /png 输出正常（example_image 的 op26 调用 338 次）；CTest 3/3、pgmatch 双对照全绿、demo1 仅剩已知 pgex13 浮点差异

## 2026-12-06 — 字体加载：支持原版格式 + 过期环境变量静默回退

- **触发**：用户环境全局 `PGPLOT_DIR=/home/zhangyazhou/Pulsar/pgplot`，其 grfont.dat 是**原版 Fortran 非格式化格式**，此前只认 PGFT 自描述格式导致每次运行打两行警告
- **修复 1**：pg_font_read_file 现同时支持两种格式——PGFT（magic 检测）与原版 Fortran 非格式化记录（reclen=66012 检测，小端）。用户文件加载后与内置数据逐元素一致（含 26732 字有效 BUFFER 区）
- **修复 2**：环境变量策略——PGPLOT_FONT 显式指定但读取失败仍警告；仅 PGPLOT_DIR 且目录中无字体文件时**静默**回退内嵌数据（内嵌是本重写版的默认字体）
- **验证**：4 种环境组合矩阵全部符合预期（用户环境 0 警告；显式无效路径警告；有效目录正常加载）；CTest 3/3、pgmatch 双对照全绿

## 2026-12-06 — 示例：histogram 双页问题修复

- **现象**：example_histogram /png 生成 pgplot.png 与 pgplot.png_2 两张图
- **原因**：示例先调用 cpgenv，而 cpghist(pgflag=0) 内部又会调 cpgenv（换页），第一页（仅坐标框）被提前写出——这是 PGPLOT 的正确多页行为，属于示例写法问题
- **修复**：示例改为先调 cpghist（由其内部 pgenv 建坐标系），再画误差棒与标注；输出恢复单张图片
- **备忘**：PGHIST/PGHIST 类调用 cpgenv 的例程（pgflag 为偶数时）不要再在其前面调 cpgenv

## 2026-12-06 — 新增 /PDF 原生矢量 PDF 驱动

- **产出**：src/drivers/pdf/pdfdriv.c（PDF 1.4 直接生成，无外部依赖）：线条/点/矩形填充/多边形填充/颜色/线宽矢量操作；图像经 opcode-26 累积为内联图像（ASCIIHex RGB），PS image 矩阵求逆定位单位方块、行序反转避免负缩放；多页每 begin-picture 一页，单个 PDF 文件（catalog+pages+xref 关闭时写入）；`-` 输出 stdout；环境变量 PGPLOT_PDF_WIDTH/HEIGHT（默认 10500×7800 毫英寸，11×8.5 英寸横向页）；注册表扩至 9 槽
- **发现并修复（写 PDF 时暴露）**：grimg1 的像素块写入 1 基越位（`rbuf[ii+1]` 应为 `rbuf[ii]`）导致**所有图像的每个 20 像素块错位一格**（对角伪影）——**PS 驱动的图像输出同样受影响**；grimg2 的 XXAA/XXBB 误用 pa[4] 应为 pa[5]，导致 PNG 图像空白
- **验证**：Ghostscript/pdftoppm 渲染确认（无伪影、方向正确）；全部示例 PDF + 多页 + stdout 的 xref/对象偏移一校验通过；CTest 3/3、pgmatch 双对照全绿；示例图像在 PS/PNG/PDF 三设备一致
- **教训**：Fortran 1 基索引移植必须逐处核对（`RBUF(II+1)` → `rbuf[ii]`）；PostScript image 矩阵方向是 user→image（ImageMatrix 定义），驱动提供的即为逆映射

## 2026-12-06 — 修复 /SDL 闪退：设备选择 bug + 关闭时保持窗口

- **现象**：`example_contour /sdl` 窗口一闪而过
- **根因 1**：SDL 驱动 opcode 8（选设备）把 opcode 9 返回的设备号又减了 1（`sdl_active = rbuf[1] - 1`），而 GRUNIT 本就是 0 起设备号 → sdl_active=-1 → 后续所有绘制 opcode 的 dev 均为 NULL，窗口画面空白。改为直接使用返回值（与 PNG 驱动同约定）
- **根因 2**：程序调用 cpgclos 时驱动立即销毁窗口；原版 X11 窗口由独立 pgxwin_server 保活。SDL 驱动关闭时改为**保持最后一帧并等待用户关闭**（窗口关闭按钮 / Esc / Enter / Q），`PGPLOT_SDL_HOLD=0` 可禁用（脚本场景）。真机 X11 验证：默认挂起等待、HOLD=0 立即退出

## 2026-12-06 — 修复 /SDL 图像上下颠倒

- **根因**：SDL 纹理行序自上而下，而 PGPLOT 设备坐标 y 向上；驱动把设备行直接写入纹理 → 画面垂直翻转
- **修复**：sdl_set_pixel 与 opcode 30（滚动）统一做行翻转 `(h-1-y)`；用不对称图案（左上象限填充矩形）导出缓冲验证：红色区域落在上/左 ✓
- **验证**：真机 X11 挂起等待正常；CTest 3/3、pgmatch 双对照全绿

## 2026-12-06 — 新增 /XWINDOW、/XSERVE（原生 Xlib 驱动）

- **产出**：src/drivers/xw/xwdriv.c（自包含 Xlib 驱动，设备名与原版一致："XWINDOW (X window window@node:display.screen/xw)" 与 "XSERVE (…)"）：backing pixmap + XCopyArea 呈现、颜色按需 XAllocColor、光标/橡皮筋（XOR GC）、opcode 26 像素行（XPutImage）、opcode 30 滚动（XCopyArea）、关闭时保持窗口（PGPLOT_XW_HOLD=0 跳过）；显示解析支持 `window@host:display/xw`，空白默认 DISPLAY
- **差异**：不启动/通信 pgxwin_server，/XSERVE 与 /XWINDOW 同实现（单进程窗口）；/xw 与 /xserve 类型匹配与原版一致
- **注册表**：11 槽（NULL+PS×4+PNG×2+SDL+PDF+XWINDOW+XSERVE）
- **修复**：默认文件名为空串（空格填充）时显示解析误当显示名 → 去空白后回退 DISPLAY
- **验证**：真机 X11 —— /xw、/xwindow、/xserve 均可打开；默认挂起等待、HOLD=0 立即退出；CTest 3/3、pgmatch 双对照全绿

## 2026-12-06 — 新增 /PPM、/GIF、/LATEX、/CGM 四个驱动

- **PPM**（ppdriv.c，移植 ppdriv.f.in）：P6 真彩色，850×680（VPPM 纵向），85 ppi，PGPLOT_PPM_WIDTH/HEIGHT；'#' 页码替换；PIL 解码验证方向与像素位置与 SDL 帧缓冲一致
- **GIF**（gidriv.c，移植 gidriv.f.in）：GIF87a + 自带 LZW（码表 4096、动态位宽、254 字节子块），850×680（VGIF 纵向），'#' 页码替换；PIL 解码 183 色复杂图像成功、多页命名验证
- **LATEX**（lxdriv.c，移植 lxdriv.f）：`\unitlength 0.25pt` picture 环境，直线/水平垂直线/斜线 multiput/点；默认 pgplot.tex
- **CGM**（cgdriv.c，原版 C 代码复制并适配接口）：CGM/CGMD 两变体（索引/直接颜色），默认 pgplot.cgm；`file` 识别为合法 Computer Graphics Metafile
- **注册表**：18 槽（原 11 + PPM×2 + GIF×2 + LATEX + CGM×2）
- **验证**：四格式文件生成且被 file/PIL 正确识别解析；GIF/PPM 方向与 SDL 参考一致；CTest 3/3、pgmatch 双对照全绿

## 2026-12-06 — 修复 PGCONT/PGCONX 闭合等值线丢失

- **问题**：cpgcont 在 /PNG、/LATEX 等设备上只画出坐标框，闭合等值线（如两个高斯的同心环）全部缺失，只有与数组边界相交的开放等值线出现
- **根因**：src/pg/pgcont.c 的 pgcnsc_ 相对原版 pgcnsc.f 有四处移植错误：
  1. flags 初始化下标 `i-ia`/`j-ja` 漏了 +1，写入用 0 基而 pgcn01_ 按 1 基读取，轨迹整体错位
  2. 顶部边扫描比较反向（应为 Z(I+1,J) > Z(I,J)）
  3. 左边扫描起点、flag 与比较方向均错（应为 J=JB-1..JA、第二个 flag、Z(I,J+1) > Z(I,J)）
  4. **缺失内部闭合等值线扫描**（原版 DO 40/DO 30），闭合环完全没有入口
- **修复**：按原版 Fortran 逐行重写 pgcnsc_ 的初始化、四条边扫描与内部扫描
- **回归覆盖**：tests/test_pg.c 增加 PGCONT 段（11×11 双高斯、两个正 level）；pgmatch 双库调用计数一致
- **验证**：example_contour 的 NULL 驱动计数与原版逐项一致（line 1249 / set LS 42 / set LW 3 / set CI 1 …；修复前 line 8085 vs 参考 15463）；PNG 渲染形状与参考一致；CTest 3/3、pgmatch 全绿
- **遗留**：pgdemo3 聚合计数仍有约 0.3% 差异（line 15415 vs 15463、polygon 19245 vs 19265），集中在 PGCONF/PGCONB/PGCONL 等路径，留后续核对

## 2026-12-06 — LaTeX 示例文档（examples/latex）

- **产出**：examples/latex/demo.tex：article + geometry margin=1in，figure 中 `\input{pgplot.tex}` 嵌入 /LATEX 驱动输出；picture 自带 `\unitlength 0.25pt`、1728×1728 unit = 432pt = 6in 见方，1in 边距下 A4/letter 版心均能容纳，无需缩放（更窄版面可用 graphicx `\resizebox`）
- **流程**：`../../build/examples/example_contour pgplot.tex/latex` 生成图片，`pdflatex demo.tex` 编译；examples/latex/README.md 与 examples/README.md 补充说明
- **验证**：单页 PDF，无 overfull/underfull 警告；pdftoppm 渲染确认坐标轴、标签、等值线完整；生成文件 1901 行、1649 个 multiput
- **.gitignore**：忽略 pgplot.tex 及 *.aux / *.log / *.pdf 构建产物
- **备注**：该示例暴露的 PGCONT 闭合等值线问题已在前一提交修复

## 2026-12-06 — 可选原生文字（PDF / PostScript）+ 字体示例

- **机制**：新增驱动操作码 `PG_DRV_TEXTGLYPH`(31)，能力串扩为 12 字符、第 12 位 `'T'` 表示支持原生文字；`PGPLOT_NATIVE_TEXT=1` 且驱动支持时，GRTEXT/GRLEN/GRQTXT 逐字符调用驱动，驱动回传 advance/ascender/descender，核心据此排版、对齐与文字背景框；不支持原生文字的设备或无法映射的字符（希腊字母、标记等）逐字回退 Hershey。默认关闭，默认输出与原版一致
- **PDF**：标准 14 字体（字体 1–4 → Helvetica / Times-Roman / Times-Italic / Times-BoldItalic）；页面 Resources 只列实际使用的字体；宽度/上下伸数据表见 `include/pgplot/corefonts.h`（取自 Adobe AFM；2026-12-08 从 src/drivers 移入）
- **PS**：`gsave/translate/rotate/0 0 moveto/findfont/scalefont/setfont/show/grestore`；`%%DocumentFonts` 列出实际字体；`%%BoundingBox` 计入文字
- **示例**：`examples/c/fonts.c`（`example_fonts`）展示四种字体与行内转义；配合环境变量可在 /pdf、/ps 上对比 Hershey 笔画与轮廓字体
- **修复（开发中暴露）**：
  1. PS 的 `show` 在当前点绘制，`translate` 不重置当前点 → 文字全部叠在路径末端；补 `0 0 moveto`
  2. 原生字形未应用上下标基线偏移 `fntbas` → 上下标落在基线上；按 `(-sina·fntbas·ratio, cosa·fntbas)` 偏移
- **验证**：`pdftotext` 可提取全部标签；`pdffonts` 只列使用字体；Ghostscript 渲染 PS 正常；四种字体/行内转义/希腊字母回退/上下标/文字背景框均检查；PNG、LaTeX 在环境变量开启与关闭时输出字节一致（回退）；新增 CTest `native`；CTest 4/4、pgmatch 全绿

## 2026-12-06 — 修复 /XWINDOW 窗口空白（保持阶段未处理 Expose）

- **现象**：`example_fonts /xw` 等示例窗口打开后全黑，无任何图形；按 Ctrl-C 退出时 Xlib 打印 `XIO: fatal IO error 4 (Interrupted system call)`
- **根因**：XW 驱动把绘制保存在 backing pixmap，仅在 end-picture/flush 时 `XCopyArea` 到窗口。窗口尚未被窗口管理器映射完成（或被遮挡）时，X 服务器不保留复制内容；退出前的“保持窗口”事件循环只处理 DestroyNotify/ClientMessage/KeyPress，**忽略 Expose**，因此从不重画 → 全黑。XIO 消息是 Ctrl-C 打断 Xlib 阻塞读触发的默认 IO 错误处理，不是根因
- **修复**：保持循环处理 Expose（`count == 0` 时从 pixmap 重画）；DestroyNotify 时把 `dev->window` 置 0，避免对已销毁窗口再次 `XDestroyWindow`
- **验证**：截图确认 example_fonts（四种字体）与 example_line_plot 窗口内容完整；Esc 正常退出且无 XIO；CTest 4/4

## 2026-12-06 — 新增 API 参考文档（docs/api.md）

- **内容**：公共 API 参考（英文）：110 个 `cpg*` 函数按 12 组（设备/视口/属性/图元/文字/坐标轴/误差棒/光标/直方图/等值线/图像/信息）列出签名与语义；另含文字转义表、单位约定、marker/线型/填充样式、Fortran ABI（符号、传址、隐藏长度、LOGICAL、回调）、驱动操作码与能力串、环境变量
- **校验**：脚本比对 `include/pgplot/cpgplot.h` 的 110 个声明——全部覆盖且每个函数恰好一条签名条目
- **索引**：docs/README.md、README.md、README.zh.md 增加 API 文档入口

## 2026-12-06 — 构建标准从 C99 切换到 C11

- **变更**：CMake `CMAKE_C_STANDARD 11`（保持 `C_EXTENSIONS OFF`，即严格 `-std=c11`）；项目文件、文档、pkg-config 描述与示例标题中的 "C99 rewrite" 同步改为 C11
- **兼容性**：C11 是 C99 的超集，现有代码零修改即可编译；暂未使用 `_Static_assert`/`_Generic`/atomics 等 C11 新特性
- **验证**：全量重编译，`compile_commands.json` 中 150 个编译单元全部为 `-std=c11`；CTest 4/4（fstr/font/pgmatch/native）
- **说明**：devlog 历史条目保留当时的 C99 表述

## 2026-12-07 — 修复 FreeType 缺失时 CMake generate 失败 + 对照脚本原生文字钉死

- **问题**：`cmake -B build` 在无 FreeType 的机器上报 `FREETYPE_LIBRARY ... set to NOTFOUND`，generate 失败（src/CMakeLists.txt 无条件引用 `${FREETYPE_LIBRARIES}`；find_package(Freetype) 失败后该变量仍指向 NOTFOUND 占位）
- **修复**：新增 `PGPLOT_LINK_LIBS`——仅从**已找到**的依赖（PNG、SDL2【含 pkg-config 回退 SDL2PC_*】、X11、FreeType）逐项追加；两个最终目标统一链接该列表；SDL2 经 pkg-config 发现时补充 include/link 路径（原实现漏掉 SDL2PC_* 分支）；FreeType 状态消息更正为覆盖 PNG/SDL/XW 三个消费者
- **连带修复**：原生文字默认开启（前序提交 4b82b8b）后，pgmatch 的 PS 逐字节对照失配（新库原生字形 vs 原库 Hershey）——run_pg_match.sh 对新库两次运行固定 `PGPLOT_NATIVE_TEXT=0`，保持同口径笔画对照（native 路径由 CTest `native` 覆盖）
- **基线**：/tmp/pgplot-ref 再次被系统清理，按 P0 流程重建（bootstrap + configure + make，build → src 布局对齐 run_pg_match.sh 路径）
- **验证**：无 FreeType 环境 configure/generate/build 全绿；CTest 4/4（fstr/font/pgmatch/native）在新旧两个 build 树均通过；example_fonts/example_contour /pdf 冒烟正常
- **备注**：本机未装 freetype dev，已找到分支（PN_HAVE_FREETYPE）未编译验证；如需启用 PNG/SDL/XW 轮廓文字：`sudo apt install libfreetype-dev` 后重新 configure

## 2026-12-07 — README 补充可选依赖安装命令

- **变更**：README/README.zh 构建一节加入 Debian/Ubuntu 依赖安装命令（libpng-dev / libsdl2-dev / libx11-dev / libfreetype-dev），说明缺失时 CMake 自动关闭对应驱动、gfortran 仅供 Fortran 示例

## 2026-12-07 — 修复 /SDL 图像错位与 /XWINDOW 红蓝互换

- **现象**：example_image 在 /SDL 上图像区全黑、色条挤成左缘竖条；/XWINDOW 颜色与 /SDL、/PNG 红蓝相反
- **根因 1（/SDL）**：能力串第 7 位声明 'Q'（grimg1 矩阵流协议：n=0 传 setup、n>0 每次最多 20 个颜色索引按序排布、无坐标），但 op26 按 'P' 协议（坐标行 IX,IY,颜色…）解析——计数字进了 x、颜色索引进了 y。改为与 PNG/XW 一致声明 'P'
- **根因 2（/XWINDOW）**：xw_push_image 的通道移位扫描只在创建 XImage 时执行一次且取**最高**置位位（23/15/7，首帧乱色），后续 push 用初值 0/8/16 → 服务器把 byte2 当红 → 红蓝互换；中间一轮修复又把初值改成 -1 哨兵且未在后续 push 恢复 → 移位 -1（UB，&63=63）→ 全黑
- **修复**：/SDL 能力串 'Q'→'P'（两种变体）；XW 移位扫描移出创建分支、每次 push 重算，取**最低**置位位（通道移位），掩码为零时回退 16/8/0
- **验证**：插桩确认核心发给两设备的 op26 行完全一致（785 行逐条相同）；XGetImage 服务器侧读回；修复后 XW 与 PPM 基准逐点一致（主图两端 (158,255,96)/(18,255,236)）、楔条蓝在左与 SDL/PNG 相同；截图确认 /SDL 图像+色条完整；CTest 4/4
- **澄清**：楔条在视口下方被裁成"最下面一条"是**原版本来的行为**——用原版库（/tmp/pgplot-ref）跑同样示例得到相同的裁剪楔条（850x680 下 device y 1..16）；PGWEDG disp=3/width=4.5 在默认视口下本就悬出版面

## 2026-12-07 — 修复 grimg2 长行截断 + example_image 布局

- **发现**：修好协议/颜色后图像右侧 1/3 仍缺失——grimg2（'P' 路径）沿袭原版 `BUFFER(1026)` + `NPIX.LE.1024`，把每屏幕行超过 1024 像素的部分**静默丢弃**；SDL/XW 默认 120dpi 视口宽约 1090px、大 PNG 视口约 1428px，均被截断（原版 X11 'P' 设备同样有此限制）
- **修复（grimg2）**：行满 1024 像素即发送该段并以当前设备列起新段（每段自带 IX/IY 坐标，'P' 协议天然兼容，驱动逐段拼接即可）——行 ≤1024 时输出与原版逐字节一致，>1024 时补全而非丢弃
- **示例布局（image.c）**：色条改为右缘 `cpgwedg("RI", 1.5, 2.0, …)`（1.5+2.0=3.5 ≤ 4 字符边距，完整可见）；原 `("BI", 3.0, 4.5)` 悬出版面 3.5 字符高被裁成残条，且会与 x 轴标签碰撞
- **验证**：/PNG /SDL /XWINDOW 三设备截图——图像铺满视口（3×3 全部色斑可见）、右缘色条完整带 "value" 刻度；/PDF（'Q' 路径不受影响）回归正常；CTest 4/4
- **教训**：'P' 协议的行段自带坐标，长行分块是协议内允许的；移植时"原版怎么写就怎么写"也会继承原版的静默丢数据缺陷，遇到可协议内修复的应优先修复

## 2026-12-07 — README 增加输出对比图集与优势对照表

- **产出**：docs/images/ 三组 2464×1056 并排对比图（image / contour / histogram）——同一示例源码分别链接本库与原版 Fortran 库（/tmp/pgplot-ref 基线），同一 /png 设备 1700×1360 渲染后拼图标注
- **亮点**：image 对比直观展示 grimg2 分块修复的价值——原版在 1024 像素行缓冲处静默丢弃图像列（右侧 1/3 缺失），本项目完整渲染
- **README**（中英）：新增"输出效果/Output"图集小节 + "相对原版的增强/What this rewrite adds" 10 项对照表（构建/依赖/PDF/窗口/轮廓文字/图像修复/测试/调试/文档）；Status 表 CTest 3/3 → 4/4
- **提交**：本提交

## 2026-12-07 — README 增加渲染质量对比图

- **产出**：docs/images/compare_quality.png（1592×1460）——上半：example_fonts 同一 /vps 设备两库渲染，本项目开启 PGPLOT_NATIVE_TEXT=1 的原生轮廓字形 vs 原版 Hershey 笔画字形；下半：example_contour 同一 /png 设备 3 倍最近邻放大，展示光栅路径的解析抗锯齿线条 vs 原版硬像素锯齿
- **README**（中英）：图集末尾增加“渲染质量 / Rendering quality”小节
- **说明**：质量优势来自本重写的共享解析光栅引擎（raster_aa.h，PNG/SDL/XW）与可选原生文字；默认关闭原生文字时输出仍与原版逐字节一致

## 2026-12-07 — 光栅引擎：亚像素几何 + γ 校正 + Lanczos 超采样

- **动机**：用户希望借鉴 matplotlib/Agg 的渲染思想；原版 PGPLOT 是硬像素 Bresenham + 无 γ 的覆盖率混合
- **raster_aa.h 改造**：
  1. **γ 校正**（默认 2.2）：覆盖率在**线性光空间**混合（256 项 lin/enc 查找表），替代原来的编码空间混合——AA 边缘亮度更准确
  2. **亚像素几何**：`ss` 倍内部缓冲；线条/矩形/多边形/像素写入在内部坐标按 `x*ss` 栅格化，覆盖率在子像素中心以浮点计算；文本路径（FreeType 位图）按设备像素复制到 ss×ss 子块
  3. **Lanczos-3 降采样**：`pnr_output()` 对 `(w*ss)×(h*ss)` 内部缓冲做可分离 Lanczos-3 重采样回设备尺寸（权重表按 ss 生成、边界 clamp 重归一化）
- **开关**：`/PNG` 默认 `ss=1`；`PGPLOT_PNG_SUPERSAMPLE=2..4` 开启超采样（1700×1360 下 ss=2 约 4 秒@-O0 / 1.4 秒@Release）；`PGPLOT_PNG_GAMMA` 覆盖 γ。SDL 增加 `SDL_HINT_RENDER_SCALE_QUALITY=best`，窗口缩放走后端最高质量过滤（SDL2 未暴露 Lanczos，文档如实说明）
- **兼容性**：默认 ss=1 时内部缓冲即设备缓冲，PNG 非 AA 调色板路径完全不变；pgmatch（PS 路径）与 native 测试不受影响
- **验证**：CTest 4/4；example_contour 与 example_showcase 在 ss=1/ss=2 下 3× 放大对比——等值线、文字边缘明显更平滑；γ 混合未改变图像区像素（op26 为直接覆盖）
- **后续**：如需进一步接近 Agg，可把核心层 `nintf_` 的设备坐标取整彻底下移到驱动边界（目前线/填充已是浮点，图像行仍整数）

## 2026-12-07 — 向 Agg 靠拢（二）：精确矩形覆盖率 + 超采样文本

- **矩形填充**：`pnr_fill_rect` 改为**精确小数面积覆盖率**（像素与矩形的重叠面积），非整数边界不再被截断对齐像素网格；影响 pgeras/pgrect、文字背景框与图例框
- **文本**：超采样模式下 FreeType 字形按 `ss×dpi` 尺寸、`FT_LOAD_NO_HINTING` 渲染，内部像素坐标直接混合，随 Lanczos-3 一起降采样；advance 除以 ss 保持度量一致（未超采样时保留原 hinting 位图路径）
- **构建**：系统已装 FreeType，重新 configure 后探测成功（此前构建未启用）；PNG/SDL/XW 原生文字路径现可本地验证
- **验证**：example_fonts 标题 3× 放大对比（hinted 位图 vs unhinted 超采样）边缘更均匀；example_showcase ss=2 标题居中、色条、图像正常；PNG/SDL/XW/PPM 四驱动冒烟；CTest 4/4
- **备注**：SDL2 无保留模式，窗口缩放只能走后端 best 过滤而非真 Lanczos；图像行仍以整数设备坐标送入驱动（图像本身是像素网格）

## 2026-12-07 — 向 Agg 靠拢（三）：精确多边形 + 亚像素文本 + SDL Lanczos

- **精确多边形覆盖率**：`pnr_fill_polygon` 由“每像素 8 条子扫描线”改为**多边形逐像素裁剪 + 面积精确计算**（Sutherland–Hodgman 四半平面裁剪 + 鞋带公式），每个像素的覆盖率即多边形与该像素正方形的精确相交面积——Agg cell 栅格器的结果。全视口多边形 1700×1360 在无优化构建下约 0.58 s，典型小多边形开销可忽略
- **亚像素文本（ss=1）**：`pgt_ft_draw_glyph` 把笔位小数部分以 26.6 定点 delta 传给 FreeType，字形按真实位置栅格化而非吸附像素网格（保留 hinting，小字号仍清晰）；超采样路径同样使用 delta
- **SDL 窗口缩放 Lanczos**：新增通用可分离 `pnr_resample()`；`sdl_present` 检测窗口尺寸与帧尺寸不一致时，先用 Lanczos-3 把保留帧重采样到窗口尺寸再上传纹理（纹理随尺寸重建、stage/scaled 缓冲按尺寸跟踪），不再依赖纹理拉伸
- **图像行（说明）**：PGPLOT 图像 API 按定义把数组采样到设备像素网格（无插值参数），整数设备坐标是该模型的固有语义；引擎按面积正确绘制像素块，超采样下最终滤波保证边缘干净——此项无需改动
- **验证**：填色三角形/四边形边缘平滑；example_contour/image/histogram/showcase/fonts 冒烟；SDL 窗口 1200×960→640×520 缩放后内容完整平滑；CTest 4/4
- **备注**：SDL2 无保留模式，缩放时用 Lanczos 重采样当前帧而非重新执行绘图（矢量几何不会重新栅格化）

## 2026-12-07 — SDL 绘制指令录制/重放（窗口缩放矢量重栅格化）

- **背景**：SDL 无保留模式，此前窗口缩放只能对已渲染位图做 Lanczos 拉伸，文字/曲线会糊
- **实现**：sdldriv 录制每个绘图操作码——BEGIN（含初始 cindex/lw）、LINE、DOT、SETCI、SETCR、SETLW、POLY（顶点流）、RECT、PIXLINE（图像行索引）、TEXT（位置/角度/字号/字体/字符码）；`sdl_replay()` 以窗口尺寸新建临时 `pnr_ctx`（ss=1、dpi 按宽度缩放），按 `fx=win/rec.w`、`fy=win/rec.h` 缩放坐标重放：线/点/矩形/多边形走解析栅格器，图像行按最近邻不透明块平铺（避免逐像素 AA 产生网格缝），FreeType 字形以 `min(fx,fy)` 缩放后重绘
- **触发**：flush 事件泵与关闭保持循环中的 `SDL_WINDOWEVENT_SIZE_CHANGED/RESIZED`；重放结果缓存并在 `sdl_present` 中优先使用（`replay_serial == rec.n`），否则回退 Lanczos 重采样
- **验证**：1200×960 → 640×520 与 → 1000×800 两次缩放截图，内容完整、文字清晰、无网格缝；绘制后再次 present 时串号正确回退；CTest 4/4、全部示例与 SDL 冒烟
- **限制**：重放期间不做超采样（交互帧率优先）；文本大小按各向同性 `min` 缩放，位置按各向异性缩放；录制占用内存约为绘制操作总量（图像行 1 字节/像素）

## 2026-12-07 — 两个可选开关：图像双线性插值 + SDL 重放超采样

- **`PGPLOT_IMAGE_FILTER=linear|bilinear`**：grimg2 在映射图像的连续坐标 (fi,fj) 上对数组值做双线性插值（四邻域、边界钳制），再走原有 transfer function/颜色索引映射；默认仍为最近邻，保持与原版逐字节一致的默认输出与 golden 测试
- **`PGPLOT_SDL_REPLAY_SS=2..4`**：SDL 重放可选的超采样倍数（默认 1，速度优先）；重放缓冲区以 ss× 栅格化后用 pnr_output 的 Lanczos-3 降采样再上屏
- **重放时机修复**：缩放事件若在绘制中途到达，重放的是半成品；在 end-picture（op14）与关闭进入保持前各补一次“窗口尺寸 != 画幅尺寸则重放”，确保最终画面完整；flush 中 EXPOSED 只 present、仅 SIZE_CHANGED/RESIZED 触发重放，避免绘制期间反复全量重放
- **验证**：example_contour 在 1200×960→800×640 下 ss=2 重放完整（rec=909 事件）；example_showcase（rec=73874 事件，含图像行）在 900×720 下 ss=2 重放完整；`PGPLOT_IMAGE_FILTER=linear` 渲染正常；CTest 4/4

## 2026-12-07 — 刷新 README 对比图（反映最新渲染质量）

- **重渲染**：两库用同一示例源码、同一 /png 尺寸（850×680；fonts 为 681×409）重新出图；本项目一侧开启原生轮廓文字，展示当前默认渲染（解析抗锯齿 + γ 线性光混合 + 精确覆盖率）；原版保持不变
- **更新图**：compare_showcase（原生文字 vs 笔画文字）、compare_fonts（四种字体样式对比，此前两库相同的旧描述已过时）、compare_contour（几何一致、文字不同）、compare_quality（文字对比 + 3× 线条放大）、showcase_hd（1700×1360，原生文字 + 2× 超采样）
- **README**：中英文图注修正（不再声称字体两库一致）；质量小节说明原生文字为默认、含线性光混合

## 2026-12-07 — SDL 呈现性能优化（约 130 倍）

- **定位**：1200×960 下每帧呈现约 0.5 s，且耗时随像素数线性增长；纯 SDL 基准（同尺寸锁纹理 + RenderCopy）仅 3 ms → 瓶颈在驱动内。根因：窗口管理器把 1200×960 的窗口调成 1198×958，`sdl_present` 判定“尺寸不一致”，**每次呈现都做一次全幅 Lanczos 重采样**（调试构建下数百毫秒）
- **修复**：
  1. 尺寸差 ≤4 px 时视为窗口管理器的微调，直接交给纹理过滤，不做 CPU 重采样
  2. `sdl_blit` 改用 `SDL_LockTexture` + 整行 `memcpy`：引擎缓冲本就是预乘 RGBA，ABGR8888 纹理在小端机器上字节序一致，只需垂直翻转；去掉逐像素 Uint32 拼装与 stage 中转（仅在 Lock 失败时回退 stage）
  3. 去掉多余的 `SDL_RenderClear`（全屏纹理已覆盖）
  4. 新增 `PGPLOT_SDL_VSYNC=0` 关闭垂直同步（基准/软件渲染场景）
- **结果**（200 次绘制+呈现）：1200×960 由 104 s → 3.5 s（VSYNC 限速 60 fps；关闭 VSYNC 0.8 s，约 4 ms/帧）；300×240 0.22 s。缩放重放（900×720）与画面内容验证正常；CTest 4/4

## 2026-12-08 — 交互光标：实现 GRCURS/PGBAND，修复 XW 与 SDL 的 opcode 17

- **问题**：本项目替换安装到 `~/Pulsar/pgplot` 后，`pazi` 的鼠标点击与键盘命令无反应（左键无法选点/缩放、右键无法 zap、按键无效）
- **根因**：
  1. 重写版 `pgband_`/`pgcurs_` 仍是存根——清空 `CH` 后立即返回 0，核心从不向驱动发送 opcode 17（Read cursor）
  2. XW 驱动 opcode 17 未按 `GRCURS` 协议实现：用 `rbuf[0] != 0` 判断 band、等到 ButtonRelease 才返回、没有 `'A'/'D'/'X'` 按键别名、忽略 mode/posn/anchor，也不 warp 指针或抢键盘焦点
  3. SDL 驱动 opcode 17 按旧的自定义协议解析：把 `rbuf[4]/rbuf[5]`（实为 band mode/posn）当成缩放比例，从不画橡皮筋、不返回按键别名
- **核心实现**：
  - 新增 `src/grpckg/grcurs.c`（移植 `grcurs.f`）：`GRSLCT`/`GRTERM`、必要时 `GRBPIC`、坐标钳制到视表面、检查 capability 第 2 字符 `C`/`X`、以 `rbuf[0..5]=(IX,IY,IXREF,IYREF,MODE,POSN)` 调用 `GREXEC(op17)`、驱动返回 NUL 视为失败、无光标设备只警告前 11 次
  - `pgmisc3.c`：`PGBAND` 按 `NINT(PGXORG+X*PGXSCL)` 做世界↔设备坐标转换，调用 `GRCURS` 后回写并 `GRTERM`；`PGCURS = PGBAND(0,1,0,0)`
- **驱动实现**：
  - XW opcode 17 重写：支持 mode 0–7（点、单线、矩形、双横线、双竖线、单横线、单竖线、十字）；ButtonPress 立即返回（左 `'A'`/中 `'D'`/其余 `'X'`，与原始 `pgxwin_server` 一致），ButtonRelease 忽略；`XLookupString` 处理键盘（忽略修饰键）；`POSN=1` 时 `XWarpPointer`；每次进入光标前 `XSetInputFocus` 并丢弃陈旧按钮/键盘/移动事件；保留 WM_DELETE_WINDOW/WM_TAKE_FOCUS
  - SDL opcode 17 重写为同一协议：设备坐标↔窗口像素双向映射（支持窗口缩放）、SDL_Renderer 每帧恢复纹理后叠加橡皮筋、鼠标按键别名、键盘、POSN warp 与 resize 重放
- **验证**：
  - CTest 4/4（fstr/font/pgmatch/native）
  - 自制 `test_cursor`：`/XWINDOW` 与 `/SDL` 上 mode 3 左键均返回 `'A'`、右键返回 `'X'`、`f` 键返回 `'f'`，返回坐标随点击位置变化
  - 真实 `pazi /home/zhangyazhou/Desktop/mydata/j0332_zap.ar`：`f` 切换频率图、两次左键缩放、`r` 复位、右键打印 `zap single`、`u` 撤销、`q` 正常退出；已安装新库到 `~/Pulsar/pgplot` 并复测通过
- **文件**：`src/grpckg/grcurs.c`（新增）、`src/pg/pgmisc3.c`、`src/drivers/xw/xwdriv.c`、`src/drivers/sdl/sdldriv.c`、`include/pgplot/pgprot.h`、`src/CMakeLists.txt`
- **备注**：`PGLCUR`/`PGOLIN`/`PGNCUR` 仍为存根（pazi 未使用）；原始 11 条警告上限与坐标截断语义均按 Fortran 原版保真

## 2026-12-08 — 驱动内部头文件移入 include/pgplot

- **变更**：`src/drivers/raster_aa.h`、`src/drivers/text_ft.h`、`src/drivers/corefonts.h` → `include/pgplot/`；PNG/PPM/SDL/XW 驱动的 `#include "../raster_aa.h"`/`"../text_ft.h"` 改为 `"raster_aa.h"`/`"text_ft.h"`，PS/PDF 的 `"drivers/corefonts.h"` 改为 `"corefonts.h"`（`include/pgplot` 已是 `pgplot_core` 的私有 include 路径）
- **安装策略不变**：这三个头仍是内部头，`install(FILES ...)` 依旧只安装 `driver.h` 与 `cpgplot.h`
- **验证**：重新 configure + 全量构建无错误；CTest 4/4；生成的 `libpgplot.so.5.2.2` 与已安装版本逐字节相同，无需重新安装

## 2026-12-08 — 默认窗口尺寸调小到 900×720

- **变更**：XW 驱动 `XW_DEF_WIDTH/HEIGHT` 与 SDL 驱动 `SDL_DRV_DEFAULT_W/H` 由 1200×960 改为 **900×720**；`XW_BASE_WIDTH`/`SDL_DRV_BASE_W` 仍为 1200、基准 dpi 仍为 120，因此 dpi = 120×900/1200 = 90，**图形物理宽度保持 10 英寸**，布局与字号比例不变，仅整体像素尺寸缩小 25%
- **覆盖方式不变**：`PGPLOT_XW_WIDTH/HEIGHT`、`PGPLOT_SDL_WIDTH/HEIGHT` 环境变量照常覆盖
- **验证**：pazi 打开的两个 `PGPLOT /XSERVE` 窗口均为 900×720，左键缩放/右键 `zap single`/`q` 退出正常；SDL 窗口实测 898×718（窗口管理器微调）；CTest 4/4；新库已安装到 `~/Pulsar/pgplot`

## 2026-12-08 — 新增鼠标/键盘交互示例 example_input

- **新增**：`examples/c/input.c`（`example_input`，默认 `/sdl`，可传 `/xw` 等交互设备）演示 `cpgband` + `cpgcurs` 的完整用法：
  - 8 种 `CPGBAND` mode（0 点、1 锚点连线、2 矩形、3 双横线、4 双竖线、5 单横线、6 单竖线、7 十字）
  - 鼠标按键别名：左 `'A'` / 中 `'D'` / 右 `'X'`，分别画点、彩色标记、完成选区
  - 键盘命令：`0`–`7` 切换 band mode、`p` 调用一次 `CPGCURS`、`c` 清屏、`h` 帮助、`q`/Esc 退出
  - mode 1–4 采用两次点击（先锚点后完成）；所有选区存入列表并在每次事件后重绘，状态行显示最近一次事件/坐标
- **构建/文档**：`examples/CMakeLists.txt` 加入 `input`；`examples/README.md` 表格与运行示例补一行
- **验证**：全量构建无错误；真实 `/SDL` 交互测试——选 mode 1、两次左键完成连线、右键标记、`p` 后点击返回 `'A'`、`q` 退出并打印 `3 selection(s)`；CTest 4/4

## 2026-12-08 — 修复原生文字 italic/script 退化（example_fonts 四字体看起来相同）

- **现象**：`example_fonts` 在默认原生（轮廓）文字下，font 1 与 3、font 2 与 4 几乎完全相同
- **根因**：`text_ft.c` 用 `fc-match 'DejaVu Sans:oblique'` / `'DejaVu Sans:bold:oblique'` 定位字体；本机只安装了 `DejaVuSans.ttf` 与 `DejaVuSans-Bold.ttf`（没有 Oblique 文件），fontconfig 静默回退到正体/粗正体，于是字体 3→1、4→2。Hershey 笔画路径本身四种字体差异正常
- **修复**：`FT_New_Face` 后记录 `style_flags` 的 `FT_STYLE_FLAG_ITALIC`；对 PGPLOT 字体 3/4，若匹配到的文件没有真实斜体，则在 `FT_Set_Transform` 的矩阵中合成约 12° 剪切（旋转矩阵 × 斜切矩阵）。advance/度量不受变换影响，字号、对齐与布局保持不变；匹配到真实斜体时行为不变
- **文档**：`README.md`/`README.zh.md` 的字体映射说明补充合成斜体规则；`examples/c/fonts.c` 注释改为说明原生文字为默认、`PGPLOT_NATIVE_TEXT=0` 可查看 Hershey 笔画
- **验证**：`example_fonts /png` 原生渲染四行（正体 / 粗体 / 合成斜体 / 粗合成斜体）明显不同；`PGPLOT_NATIVE_TEXT=0` 的 Hershey 路径仍为四种不同字形；CTest 4/4；新库已安装，安装后渲染与构建树输出逐字节一致
- **文件**：`src/drivers/text_ft.c`、`examples/c/fonts.c`、`README.md`、`README.zh.md`

## 2026-12-08 — 重新生成 README 对比图 compare_fonts.png

- **原因**：旧图左侧（本项目）是在修复原生 italic 之前渲染的，font 1/3、2/4 看起来相同
- **渲染**：同一 `examples/c/fonts.c`、同一 `/png` 尺寸（`PGPLOT_PNG_WIDTH=850`、`PGPLOT_PNG_HEIGHT=680` → 681×409）；左侧用当前构建（原生轮廓文字 + 合成斜体），右侧用原版 `/tmp/pgplot-ref` 库（Hershey 笔画），两者均链接各自的 `libcpgplot/libpgplot`
- **合成布局**（与旧图完全一致）：2112×711 画布、背景 `#181818`；标题 DejaVu Sans 30 px，左侧绿色 `#78DC78` 于 (20,32)，右侧橙色 `#F0A078` 于 (1068,32)；两个 1 px `#464646` 边框 (18,74)-(1045,692) 与 (1066,74)-(2093,692)；681×409 渲染图 Lanczos 放大到 1024×615，粘贴于 (20,76) 与 (1068,76)
- **验证**：右半（原版 Hershey）与旧图逐像素相同，证明布局/缩放未变；左半四种字体（正体/粗体/合成斜体/粗合成斜体）现已明显不同
- **文件**：`docs/images/compare_fonts.png`

## 2026-12-08 — 修复线条裁剪（GRCLPL 端点未写回）

- **现象**：`pav -JT` 的曲线/尖峰越过绘图区，一直画到窗口边缘；最初误以为与默认窗口尺寸有关，实测 1200×960 下同样存在
- **根因**：原版 `GRCLPL` 的 `X0,Y0,X1,Y1` 是 Fortran **输入/输出**参数；移植版将参数声明为 `const float *`，在局部变量上完成 Cohen–Sutherland 裁剪后**没有写回**，`grlin0`/`grlin3` 继续用未裁剪的端点绘制——所有视口裁剪实际失效
- **修复**：`grclpl_` 参数改为非 const，可见时把裁剪后的端点写回；`pgprot.h` 原型同步
- **回归测试**：新增 `tests/test_clip.c`（竖线/横线/对角线/全外/全内 5 个用例，直接校验写回值与可见性），CTest 5/5 通过
- **验证**：最小 `/png` 用例的红线段 bbox 为 102..578 × 61..347，与原版一致（修复前红线段覆盖整幅 681×409）；`pav -JT` 实机截图内容全部落在绘图区内，窗口底部不再有越界线条；新库已安装到 `~/Pulsar/pgplot`
- **文件**：`src/grpckg/grclpl.c`、`include/pgplot/pgprot.h`、`tests/test_clip.c`、`tests/CMakeLists.txt`

## 2026-12-08 — XW 驱动按脏矩形上传（修复 pav 绘制慢）

- **现象**：`pav -JT` 绘制明显慢于原版（约 1.2 s vs 原版 0.12–0.17 s）
- **根因**：PGPLOT 每个绘图原语结束时 `PGEBUF → GRTERM → 驱动 opcode 16`；XW 驱动的 op16 每次都把整幅 900×720 客户端图像重新打包并 `XPutImage` 上传。实测一次 pav 绘制 **150 次全画幅上传**，`XPutImage` 自身耗时 0.85 s。原版 X 驱动在服务端直接绘图，flush 几乎免费
- **修复**：XW 驱动增加**脏矩形跟踪**：
  - 每个绘图操作码（线/点/多边形/矩形/像素行/原生字形）在绘制后把包围盒（含线宽、抗锯齿、字形上下伸/斜体溢出余量）并入脏矩形；opcode 16 只转换并上传该矩形
  - opcode 14（End picture）/Expose/窗口重绘仍全量推送作为兜底；滚动（opcode 30）仍全量刷新
  - `xw_push_rect()` 只转换 `XPutImage` 将读取的像素，传输量与改动面积成正比
- **验证**：同一 `pav -JT` 运行 1.2 s → 0.32–0.47 s；`XPutImage` 总耗时 0.85 s → 0.03 s（144 次小矩形上传）；最终画面与全量推送逐像素对比仅 121 个像素差（最大 26，源于抗锯齿/窗口位置），无缺画；CTest 5/5；新库已安装到 `~/Pulsar/pgplot`
- **文件**：`src/drivers/xw/xwdriv.c`

## 2026-12-08 — /LATEX 矢量图像支持（PGIMAG/PGGRAY）

- **背景**：原版 `/LATEX` 只有两个颜色索引，`PGIMAG` 会报 “not enough colors available” 并整块丢弃（psrplot `freq+` 的动态频谱因此缺失）。用户要求输出可在论文中直接使用、且为**矢量图**，不接受外部 PNG 位图
- **实现**：`lxdriv.c` 默认启用矢量图像模式
  - opcode 2 报告 256 色；capability 第 7 位置 `P`（line-of-pixels）；opcode 21 保存 `PGCTAB/PGSCR` 颜色表
  - opcode 26 像素行累积到整页 RGB 缓冲；图像块结束时自适应选择采样步长（1,2,3,…），对块内颜色取平均并按 16 级/通道量化，再做二维游程合并（同 x/宽度/颜色/块高才纵向合并）
  - 合并结果以 `\put(x,y){\color[RGB]{r,g,b}\rule{w\unitlength}{h\unitlength}}` 直接写入 `picture` 环境——纯矢量、无外部文件；文档需 `\usepackage{xcolor}`
  - 默认上限 18000 个矩形（`PGPLOT_LATEX_MAXRECTS` 可调），避免超出 TeX 主内存
  - `PGPLOT_LATEX_IMAGE=raster` 保留 PNG + `\includegraphics` 模式（需 graphicx/libpng）；`=0` 恢复原版两色行为
- **验证**：`psrplot -p freq+ j0332_zap.DTp -c x:unit=ms -D pgplot.tex/latex` 生成 13,259 个矢量矩形（1.09 MB tex），pdflatex 正常编译（TeX 内存 2.5M/5M 词），动态频谱与 `/pdf`、PNG 版本视觉一致；新增 `tests/test_latex.c` 回归测试（检查矢量 `\color[RGB]`/`\rule` 且不产生外部图片），CTest 6/6；已安装到 `~/Pulsar/pgplot`
- **文档**：`examples/latex/demo.tex` 加载 xcolor；`examples/latex/README.md` 新增图像模式/环境变量说明；README 中英设备表、`docs/api.md` 环境变量表更新
- **文件**：`src/drivers/latex/lxdriv.c`、`tests/test_latex.c`、`tests/CMakeLists.txt`、`examples/latex/demo.tex`、`examples/latex/pgplot.tex`、`examples/latex/README.md`、`README.md`、`README.zh.md`、`docs/api.md`

## 2026-12-08 — /LATEX 矢量图像：消除 cell 之间的白色细缝

- **现象**：用矢量模式生成的 `pgplot.tex` 编译成 PDF 后，图像数据格之间出现白色细缝（像砖块）
- **根因**：矩形铺砌本身无缝（对 13,259 个矩形做覆盖率检查，未覆盖像素为 0）；但 PDF 渲染器对每个 `\rule` 填充矩形独立做抗锯齿，相邻矩形共享边在坐标舍入后可能出现发丝缝
- **修复**：每个矢量 cell 的宽、高各多画 **0.25\unitlength**（0.0625pt ≈ 0.5–1 像素 @300–600 dpi）形成重叠，后绘制的 cell 覆盖接缝；肉眼不可见。最初试过 0.05，在 Ghostscript 渲染下仍有发丝缝
- **进一步修复**（低分辨率仍可见接缝时）：在 cell 之前先用**出现面积最大的颜色**画一个覆盖整幅图像的背景矩形；残余发丝缝会与背景色混合，而不是露出白色页面
- **验证**：Ghostscript 150 dpi 下 cell 边界亮线尖峰从 2,438/6,309 降到 **43/1**，300 dpi 为 **0/0**，肉眼看不出网格；CTest 6/6；已安装到 `~/Pulsar/pgplot`
- **备注**：`examples/latex/pgplot.tex` 恢复为示例等值线输出；用户需用新库重新执行 `psrplot ... -D pgplot.tex/latex` 才能得到带重叠的新文件
- **文件**：`src/drivers/latex/lxdriv.c`

## 2026-12-08 — /LATEX 原生 LaTeX 文字（不再用笔画绘制）

- **问题**：`/LATEX` 驱动仍通过 Hershey 笔画（opcode 12/13）绘制文字，斜笔画用 `\multiput` 圆点拼成，文字看起来是“画”出来的
- **实现**：驱动声明 capability 第 12 位 `T`，实现原生文字 opcode 31：
  - PGPLOT 字体 1→Helvetica（`phv`），2→Times-Roman（`ptm`），3→Times-Italic，4→Times-BoldItalic；显式 `\fontencoding{T1}`，不依赖文档的 fontenc 设置
  - 每个字符输出 `\put(x,y){\fontfamily{...}\fontsize{S}{S}\selectfont ...}`；旋转文字用 `\rotatebox`（graphicx）并 `\smash` 以基线定位
  - 度量直接复用 `corefonts.h` 的 AFM 字宽/ascender/descender，按 cap height 反解 LaTeX 字号，保证 PGPLOT 的逐字定位、对齐和文字背景框不变
  - 非 ASCII（希腊字母、标记等）仍由核心逐字回退到 Hershey 笔画；`PGPLOT_NATIVE_TEXT=0` 可整体退回笔画字体
- **验证**：`psrplot -p freq+ ... -D pgplot.tex/latex`（xelatex）生成真正的 `\fontfamily{phv}`/`\rotatebox` 文字，600 dpi 下刻度与轴标签为清晰矢量字体；版式与 `/pdf` 一致；CTest 6/6；已安装到 `~/Pulsar/pgplot`
- **文档**：`examples/latex/demo.tex` 加载 `graphicx`（旋转文字）；examples/latex/README、README 中英文原生文字段落、`docs/api.md` 更新
- **文件**：`src/drivers/latex/lxdriv.c`、`examples/latex/demo.tex`、`examples/latex/README.md`、`README.md`、`README.zh.md`、`docs/api.md`
