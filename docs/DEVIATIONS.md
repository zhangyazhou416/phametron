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
| 5 | TZR 参考相位直接在 TZRMJD 处求模型相位（数学等价）；TEMPO2 是把 TZR 合成观测追加进列表再减其残差 | 数值等价，避免"备用观测槽"实现 | 无（对拍一致） | M1 起生效 |
