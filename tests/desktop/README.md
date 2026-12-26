# Desktop reliability tests

This small Windows executable compiles the production desktop sources directly,
excluding the normal entry point. It tests bounded WebView2 task waits, a real
Portable R checker timeout, missing-resource failures, and in-process Form.Close
during startup. It does not automate another application's UI.

Build with the repository's pinned .NET SDK and cached WebView2 package:

```powershell
dotnet build tests/desktop/DesktopReliability.csproj -c Release
dotnet tests/desktop/bin/Release/net10.0-windows/DesktopReliability.dll waits
```

The `waits` mode runs in-process without creating per-user telemetry. Run the
other modes from a directory below an **isolated application fixture**
containing copies of `app/`, the startup scripts, and a `portable/` directory.
Use only Portable R 4.5.1 x64 and the intended portable library. A runtime/library
junction can be used read-only; never remove packages or files through it.
For missing-package tests, use a separate copied package library.

Fixture modes include `checker-timeout` (fixture `sleep.R` must sleep long enough to
trigger cancellation), `missing <expected error text>`, `seed` (full dependency
check to seed a fixture cache), `dependency_check_begin`, `shiny_process_start`,
and `shiny_frontend_usable`. The last three run the form and call its normal
Close method when telemetry reaches the specified event. Use delayed fixture
scripts to hold the requested startup phase. They return nonzero on failure.

Fixture modes use normal per-user application logs and dependency cache, so perform
them while the application is closed. Capture telemetry, owned process IDs and
listener snapshots; restore fixture scripts and run the production app normally
afterwards. The tests do not prove that Windows will allow termination after an
OS-level access denial or that a genuinely broken native WebView2 runtime will
release all of its resources.
