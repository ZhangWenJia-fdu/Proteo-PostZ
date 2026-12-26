# 第二台 Windows x64 PC 验收

用于未来已获批的 v2.3 候选包。基于 v2.2.1 开发档案的验收清单，按当前外置 WebView2 部署方式整理。使用合成输入，记录测试版本、候选 SHA-256、操作系统、架构、已有组件、网络状态、实际结果和未覆盖分支。

1. 在可写目录运行 [Inspect-TestEnvironment.ps1](Inspect-TestEnvironment.ps1)，核对 Windows 系统 ANSI 代码页及已有 WebView2、R/RStudio、.NET 和 ProteoPostZ。CP932 验收要求 `windowsSystemAnsiCodePage` 实测为 `932`，并记录普通用户启动软件后的 R `l10n_info()`。`chcp` 只记录控制台代码页，R locale 只记录 R 进程的 locale。
2. Setup EXE 需要预装机器级 x64 WebView2 Evergreen Runtime，最低版本为 142.0.3595.80。先核对实际二进制与版本，再记录断网方式和时间，断网安装候选并验证离线运行。缺失分支在确实缺运行时的隔离环境验证安装提示；可提前准备微软官方 x64 Evergreen Standalone Installer。用户控制网络状态并保留生产机共享运行时。
3. 安装后运行 [Verify-InstalledFiles.ps1](Verify-InstalledFiles.ps1) 对照同一候选的载荷清单。按普通用户检查首次依赖诊断、缓存命中、原生输入和输出 Browse、默认 Documents 目录、Unicode 路径及该次范围内的窗口尺寸和 DPI。
4. 用新输出目录及版本化合成输入验证代表性 Standard、DIA-NN、Spectronaut 和受影响的科研及可视化流程。记录输入哈希、参数、seed、导出文件、manifest 及异常。通过父 PID 链、可执行文件路径和本机监听端口核对本次桌面宿主及其 Shiny `Rscript.exe`，再记录 UI 上的 worker PID、取消和忙碌关闭结果。退出后核实这些 PID 和监听端口均已释放。
5. 记录重装、卸载及重装后的表现，检查科研输出、其他应用及共享运行时未受影响。将环境、安装、运行证据保存到私有验证目录，并明确标注未执行或未通过项。
