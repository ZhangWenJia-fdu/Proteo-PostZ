# Install, update or remove ProteoPostZ V2.3.1

## Before installation

Use native Windows x64. Setup requires administrator permission and a machine-wide Microsoft WebView2 Evergreen Runtime x64 version 142.0.3595.80 or later. The application includes Portable R, its R libraries and a self-contained .NET runtime. You do not need RStudio or a .NET SDK.

If the runtime is missing or out of date, install [Microsoft WebView2 Evergreen Runtime](https://developer.microsoft.com/en-us/microsoft-edge/webview2/) for all users. For an offline PC, download the **Evergreen Standalone Installer x64** on a connected computer and transfer it with the release files.

## Verify and install

1. On the [V2.3.1 release page](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.3.1), download the Windows release ZIP. Only the ZIP is required for installation. For the recommended checksum verification (steps 2–3), also download `SHA256SUMS.txt` to the same directory.
2. In PowerShell, open the download directory and run the following command.

   ```powershell
   Get-FileHash -LiteralPath '.\ProteoPostZ_v2.3.1_windows_x64_release.zip' -Algorithm SHA256
   ```

3. Compare all 64 hexadecimal characters with the line for this ZIP in `SHA256SUMS.txt`. A different hash means the file does not match. Stop and obtain a fresh copy from the release page. The installer is unsigned. Keep Windows security enabled.
4. Extract the complete ZIP, close any running ProteoPostZ session and run `ProteoPostZ_v2.3.1_windows_x64_setup.exe` as administrator to install the desktop application. Follow the prompts. Use the Start menu shortcut to launch as a normal user.
5. On **Input**, select a file and browse to an empty writable output directory. The default is `ProteoPostZ\outputs` under Windows Documents. Verify the loaded samples before analysis. See the [English guide](README_ProteoPostZ_v2.3.1_English.txt) or [中文说明](README_ProteoPostZ_v2.3.1_中文说明.txt).

## Update and recovery

Save current results and metadata outside the program folder. Export a backup ZIP of any managed annotation resource you need to preserve. Close the application and allow background tasks to finish before upgrading. Keep earlier outputs separate, especially for CV, correlation and combined feature rankings. After interruption, use a fresh output directory and rerun the analysis.

If Setup reports a WebView2 problem, confirm the **x64**, **machine-wide** runtime and its version. If startup fails after installation, run the **ProteoPostZ dependency diagnostic** shortcut. Avoid replacing individual bundled packages with files from another R installation.

## Uninstall

Close ProteoPostZ. Open Windows **Settings → Apps → Installed apps**, select ProteoPostZ and choose **Uninstall**. Back up any files saved in the program folder first. Keep your research outputs and any user-specific settings or logs you need. Shared WebView2 and separately installed R or RStudio are managed independently.

## 中文操作要点

使用原生 Windows x64。先确认已全机安装符合上述版本要求的 WebView2。离线电脑请提前准备微软 x64 独立安装程序。按上方命令核对发行 ZIP 的 SHA-256，确认文件名和全部 64 位十六进制字符相符。校验不符时停止安装。安装器未签名，请保留 Windows 安全防护。

完整解压后，以管理员权限运行安装程序，平时使用普通账户启动。升级或卸载前先保存结果、样本信息及需要保留的本地注释资源，关闭软件。卸载请在 Windows“设置 → 应用 → 已安装的应用”中选择 ProteoPostZ。
