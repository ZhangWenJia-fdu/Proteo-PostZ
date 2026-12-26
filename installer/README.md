# Reproducing the ProteoPostZ V2.3.0 Windows x64 Installer

V2.3.0 requires the official [proxy 0.4-29 Windows R 4.5 ZIP](https://cran.r-project.org/bin/windows/contrib/4.5/proxy_0.4-29.zip)
with SHA-256 `7c6d8015d71e2bc2c4c3797d5f141e7ebb75376e469a5cf4f4db77fb77667b51`.
Pass it as `-ProxyArchive`. The builder verifies the fixed runtime against the original inventory,
then applies the single package replacement in the new staging directory and records its file inventory.
Use `-OraBundlesDirectory` with the verified resource set and `-SanitizeScriptsDirectory` with the three
versioned source-supplement scripts for the Windows build. [Source records](../docs/SOURCE_AVAILABILITY.md#third-party-source-and-build-materials)

## v2.3 开发基线与正式发行流程

1. 固定源码 revision、SDK/NuGet、Inno、Portable R/Rlibs 与运行时基线清单。记录输入来源和哈希。
2. 在隔离输出目录进行基础 .NET publish 和白名单 staging，使用 `stage_release.py` 检查固定运行时及适用的通知补丁。使用候选 staging，不修改输入运行时。
3. 在独立 staging 内，按[构建补充说明](../docs/SOURCE_AVAILABILITY.md#build-source-supplement)中的顺序转换 R 元数据，保留原始运行时。
4. 编译正式安装器前检查 staging、嵌入元数据、日志和出包范围中的隐私信息，核对第三方许可证、声明、精确对应源码及重建或重链接材料。新增或替换依赖重新检查。
5. 用核验后的 staging 编译，校验安装/解包后的载荷及哈希，并针对最终候选执行 GUI、安装/卸载生命周期与 [第二台 PC 验收](SECOND_PC_ACCEPTANCE.md)。
6. 按发行实际内容归档安装器、ZIP、适用的源码补充、manifest、SHA-256、测试与审批记录。按授权单独执行发布。

`Build-Release.ps1` 在提供 `-SanitizeScriptsDirectory` 时，于 Inno 编译前在 staging 执行三份脱敏脚本。正式发布前须核对实际安装载荷、完成分发验收并取得发布授权。

Build inputs (do not silently upgrade): .NET SDK 10.0.404; self-contained .NET
10.0.15 win-x64; Microsoft.Web.WebView2 SDK 1.0.4258.31; Inno Setup 7.1.1 x64;
Portable R 4.5.1 and the complete fixed Rlibs from the verified baseline.
The release builder uses Python 3.11 or later and Git.

Download Inno Setup from https://jrsoftware.org/inno-setup/downloads (stable 7.1.1,
not the 7.2 preview). The build-tool installer is 14,336,568 bytes, SHA256
`8A5A6711C3766A6E5FB74F280BA0E3551E719CE94538D901FDBD1F8F9920B3F0`,
signed by Pyrsys B.V. Original license: docs/licenses/InnoSetup-LICENSE.txt.
Commercial users are requested by its publisher to purchase a license; this build
does not assert a purchased commercial entitlement.

On another build PC restore the pinned SDK/NuGet graph using desktop/README.md.
See [source availability](../docs/SOURCE_AVAILABILITY.md) for the dependency
guide, runtime requirements and package provenance.
Keep the frozen runtime as a separate build input. Use the `portable/` directory
from an authorized copy of the verified Windows payload, with `R-4.5.1/` and
`Rlibs/` immediately inside. Pass that directory via `-RuntimeDirectory`.
The tracked CSV pins every runtime file against the V2.2.0 baseline.
`renv.lock` records package versions for dependency recovery. Restoring the lock
file can recreate a development library, but the installer requires the exact
Windows runtime files in the SHA256 inventory. Use the pinned Inno Setup compiler, then run from
PowerShell:

```powershell
./installer/Build-Icon.ps1
./installer/Build-Release.ps1 `
  -InnoCompiler '<tools>/InnoSetup-7.1.1/ISCC.exe' `
  -OraBundlesDirectory '<verified-ora-bundles>' `
  -SanitizeScriptsDirectory '<extracted-build-source-supplement>' `
  -ProxyArchive '<verified>/proxy_0.4-29.zip' `
  -WorkDirectory '<new-work-directory-outside-repository>' `
  -ArtifactDirectory '<release-output-directory-outside-repository>' `
  -RuntimeDirectory '<validated-runtime-directory>' `
  -BaselineInventory './release-manifests/portable-r-4.5.1-v2.2.0-sha256.csv'
```

Build-Icon creates ICO frames (16/24/32/48/64/128/256) from the P/Z
design using Windows System.Drawing and Arial. Keep the checked-in ICO for
consistent release branding; font-renderer differences may change a regenerated file.
Do not rename the published EXE alone: AssemblyName produces matching
ProteoPostZ.exe/.dll/.deps.json/.runtimeconfig.json together.

Build-Release publishes Release, self-contained win-x64, with no PDBs. Its
new work directory contains publish/, stage/, runtime/staging SHA256 inventories
and the baseline comparison. Explicit staging includes only app/, the complete
verified portable/, docs/, the desktop publish files, three runtime scripts,
README, the installer build README, current release notes and the established ML parameter guide. It excludes
Git history, personal records, share/, tests, local outputs/logs/caches and SDKs.
Review embedded package/data/license contents as well as filenames before release.
The proxy replacement is applied in staging. Two Portable R Inno-generated
uninstaller files (`unins000.exe` and `unins000.dat`) are excluded because they
are not used to run the application and the data file embeds a workstation
installation path. The builder verifies all 36,365 runtime files against the frozen
inventory and the five approved bootstrap-datepicker notice hashes. It applies the
notice patch to the staging copy and leaves the input runtime intact.

The stable upgrade AppId is `{FA63A50E-0769-454C-AB61-352E1868B497}`.
Setup is administrator-only, with Program Files default and user-selected paths.
It accepts only native Windows x64 (not ARM64 emulation). Existing WebView2 >=
142.0.3595.80 is retained after its executable version is also checked. The all-users
installer requires a machine-wide Runtime: an elevated alternate administrator's
HKCU does not establish availability for the original user. If the Runtime check fails, Setup stops and displays the [Microsoft download page](https://developer.microsoft.com/en-us/microsoft-edge/webview2/) so the user can install Evergreen Runtime x64 separately.
The final optional launch uses runasoriginaluser; the application uses asInvoker.

Setup/uninstall guard the established desktop mutex and installation file locks,
ask the user to close normally, and do not terminate R/RStudio. Other-session
concurrent execution still requires isolated acceptance. Uninstall removes only
registered product files; there is no UninstallDelete and no output cleanup.
Users should keep research data outside the application directory. Unregistered
files and user-level state are conservatively retained.

For validation, install the actual EXE in a controlled directory, launch the
installed shortcut normally, verify owned R path/port/profile/logs, exercise
GUI imports/analysis/export, close, upgrade/reinstall/uninstall and compare file
hashes. Exercise the missing or outdated Runtime message using an isolated prerequisite test.

The installer is unsigned. SHA256 identifies a build; it is not a digital
signature or proof of a safe artifact. Build timestamps and native toolchain
metadata may change bytes: reproducible procedure is provided, bit-for-bit
determinism is not claimed. See [source availability](../docs/SOURCE_AVAILABILITY.md) for the matching sources.
