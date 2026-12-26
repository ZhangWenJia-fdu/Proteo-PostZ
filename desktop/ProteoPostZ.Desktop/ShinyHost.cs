using System.Diagnostics;
using System.Net;
using System.Net.Http;
using System.Net.Sockets;
using System.Runtime.InteropServices;
using System.Text;

namespace ProteoPostZ.Desktop;

internal sealed class ShinyHost : IDisposable
{
    private readonly StartupTelemetry _telemetry;
    private readonly string _appRoot;
    private readonly string _rscript;
    private readonly string _rLibrary;
    private readonly string _logDirectory;
    private Process? _shinyProcess;
    private readonly SemaphoreSlim _logLock = new(1, 1);
    private Task _shinyStdout = Task.CompletedTask;
    private Task _shinyStderr = Task.CompletedTask;

    public ShinyHost(StartupTelemetry telemetry)
    {
        _telemetry = telemetry;
        _appRoot = FindAppRoot(AppContext.BaseDirectory);
        _rscript = Path.Combine(_appRoot, "portable", "R-4.5.1", "bin", "x64", "Rscript.exe");
        _rLibrary = Path.Combine(_appRoot, "portable", "Rlibs");
        _logDirectory = Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "ProteoPostZ", "logs");
    }

    public string AppRoot => _appRoot;
    public int Port { get; private set; }
    public Process? Process => _shinyProcess;
    public Uri AppUri => new($"http://127.0.0.1:{Port}/");

    public async Task StartAsync(CancellationToken cancellationToken, bool forceFullDependencyCheck = false)
    {
        Directory.CreateDirectory(_logDirectory);
        string checkScript = Path.Combine(_appRoot, "check_dependencies.R");
        string fastCheckScript = Path.Combine(_appRoot, "check_dependencies_fast.R");
        string appScript = Path.Combine(_appRoot, "run_app.R");

        if (!File.Exists(_rscript))
            throw new FileNotFoundException("The bundled Portable R 4.5.1 x64 runtime was not found. System R is not used.", _rscript);
        string[] requiredResources =
        [
            checkScript,
            appScript,
            Path.Combine(_appRoot, "app", "app.R"),
            Path.Combine(_appRoot, "app", "annotations", "uniprot_all_celegans_6239_annotations.csv"),
            Path.Combine(_appRoot, "app", "annotations", "uniprot_reviewed_human_9606_annotations.csv"),
            Path.Combine(_appRoot, "app", "annotations", "uniprot_reviewed_mouse_10090_annotations.csv"),
            .. StartupIdentity.RequiredRSourceFiles.Select(relative => Path.Combine(_appRoot, relative))
        ];
        string? missingResource = requiredResources.FirstOrDefault(path => !File.Exists(path));
        if (missingResource is not null)
            throw new FileNotFoundException("A required ProteoPostZ startup or bundled analysis resource is missing: " + missingResource, missingResource);

        string appId = StartupIdentity.Compute(_appRoot, Environment.ProcessPath ?? throw new InvalidOperationException("The desktop executable path could not be determined."));
        _telemetry.Record("startup_identity_computed", new { appId, root = _appRoot });
        string cachePath = Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "ProteoPostZ", "dependency-check-cache.rds");

        bool cacheHit = false;
        if (!forceFullDependencyCheck && File.Exists(fastCheckScript))
        {
            _telemetry.Record("dependency_cache_validation_begin");
            int fastExitCode;
            try
            {
                fastExitCode = await RunDependencyCheckAsync(fastCheckScript, "dependency-cache-validation", appId, cancellationToken, TimeSpan.FromSeconds(30));
            }
            catch (OperationCanceledException) when (cancellationToken.IsCancellationRequested) { throw; }
            catch (Exception ex)
            {
                fastExitCode = -1;
                _telemetry.Record("dependency_cache_validation_error", new { error = ex.Message });
            }
            _telemetry.Record("dependency_cache_validation_end", new { exitCode = fastExitCode, cachePath });
            cacheHit = fastExitCode == 0;
            if (cacheHit)
                _telemetry.Record("dependency_check_skipped", new { reason = "validated user cache" });
            else
                _telemetry.Record("dependency_cache_miss", new { reason = "missing, invalid, or mismatched cache" });
        }
        else
        {
            _telemetry.Record("dependency_cache_bypassed", new
            {
                reason = forceFullDependencyCheck ? "user requested complete diagnostic" : "fast validation script unavailable"
            });
        }

        if (!cacheHit)
        {
            _telemetry.Record("dependency_check_begin", new { rscript = _rscript, forceFullDependencyCheck });
            int exitCode = await RunDependencyCheckAsync(checkScript, "dependency-check", appId, cancellationToken, TimeSpan.FromMinutes(20));
            _telemetry.Record("dependency_check_end", new { exitCode });
            if (exitCode != 0)
                throw new InvalidOperationException($"The bundled R dependency check failed (exit code {exitCode}). See {Path.Combine(_logDirectory, "dependency-check-stdout.log")} and dependency-check-stderr.log.");
        }

        cancellationToken.ThrowIfCancellationRequested();
        Port = ReserveLoopbackPort();
        _shinyProcess = CreateRProcess(appScript, Port);
        if (!_shinyProcess.Start()) throw new InvalidOperationException("Portable R Shiny process could not be started.");
        _telemetry.Record("shiny_process_start", new { port = Port, host = "127.0.0.1", rscript = _rscript, processId = _shinyProcess.Id });
        _shinyProcess.EnableRaisingEvents = true;
        _shinyProcess.Exited += (_, _) => _telemetry.Record("shiny_process_exit", new { exitCode = SafeExitCode(_shinyProcess) });
        _shinyStdout = ReadLinesAsync(_shinyProcess.StandardOutput, "shiny-stdout");
        _shinyStderr = ReadLinesAsync(_shinyProcess.StandardError, "shiny-stderr");

        await WaitForOwnedHttpServiceAsync(cancellationToken);
    }

    private async Task<int> RunDependencyCheckAsync(string script, string purpose, string appId, CancellationToken cancellationToken, TimeSpan timeoutDuration)
    {
        using var check = CreateRProcess(script);
        check.StartInfo.Environment["PROTEOPOSTZ_APP_ID"] = appId;
        check.StartInfo.Environment["PROTEOPOSTZ_DEPENDENCY_CACHE"] = Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "ProteoPostZ", "dependency-check-cache.rds");
        if (!check.Start()) throw new InvalidOperationException("Portable R dependency-check process could not be started.");
        _telemetry.Record("portable_r_process_start", new { purpose, processId = check.Id });
        string logPrefix = purpose == "dependency-cache-validation" ? "dependency-check-fast" : "dependency-check";
        var stdout = ReadLinesAsync(check.StandardOutput, logPrefix + "-stdout");
        var stderr = ReadLinesAsync(check.StandardError, logPrefix + "-stderr");
        using var timeout = CancellationTokenSource.CreateLinkedTokenSource(cancellationToken);
        timeout.CancelAfter(timeoutDuration);
        try { await check.WaitForExitAsync(timeout.Token); }
        catch (OperationCanceledException)
        {
            _telemetry.Record("dependency_check_process_stop_requested", new { purpose, processId = check.Id, entireProcessTree = true });
            try { if (!check.HasExited) check.Kill(entireProcessTree: true); }
            catch (InvalidOperationException) when (check.HasExited) { }
            catch (System.ComponentModel.Win32Exception ex)
            {
                _telemetry.Record("dependency_check_process_stop_failed", new { purpose, processId = SafeId(check), error = ex.Message });
                throw new InvalidOperationException($"Could not stop the bundled dependency checker (PID {SafeId(check)}). See startup diagnostics.", ex);
            }
            try
            {
                await check.WaitForExitAsync().WaitAsync(TimeSpan.FromSeconds(10));
                _telemetry.Record("dependency_check_process_stopped", new { purpose, processId = check.Id, exitCode = check.ExitCode });
            }
            catch (TimeoutException)
            {
                _telemetry.Record("dependency_check_process_stop_timeout", new { purpose, processId = SafeId(check) });
            }
            try { await Task.WhenAll(stdout, stderr).WaitAsync(TimeSpan.FromSeconds(10)); }
            catch (TimeoutException) { _telemetry.Record("dependency_check_log_drain_timeout", new { purpose, processId = SafeId(check) }); }
            if (!cancellationToken.IsCancellationRequested)
                throw new TimeoutException($"The bundled R dependency check exceeded {timeoutDuration.TotalSeconds:0} seconds and was stopped. See startup diagnostics.");
            throw;
        }
        await Task.WhenAll(stdout, stderr);
        return check.ExitCode;
    }

    public async Task StopAsync()
    {
        Process? process = _shinyProcess;
        if (process is null) return;

        try
        {
            if (!process.HasExited)
            {
                _telemetry.Record("shiny_process_stop_requested", new { processId = process.Id, port = Port });
                // Kill only this instance's R process and descendants; never enumerate other R sessions.
                process.Kill(entireProcessTree: true);
                await process.WaitForExitAsync().WaitAsync(TimeSpan.FromSeconds(10));
            }
            await Task.WhenAll(_shinyStdout, _shinyStderr).WaitAsync(TimeSpan.FromSeconds(10));
            await WaitForPortReleaseAsync(TimeSpan.FromSeconds(10));
            _telemetry.Record("shiny_process_stopped", new { processId = process.Id, port = Port });
        }
        catch (InvalidOperationException) { }
        catch (TimeoutException ex)
        {
            _telemetry.Record("shiny_process_stop_timeout", new { processId = SafeId(process), error = ex.Message });
        }
    }

    private async Task WaitForPortReleaseAsync(TimeSpan timeout)
    {
        if (Port <= 0) return;
        var deadline = Stopwatch.StartNew();
        while (deadline.Elapsed < timeout)
        {
            int? ownerPid = GetLoopbackListenerOwner(Port);
            if (!ownerPid.HasValue) return;
            if (_shinyProcess is not null && ownerPid.Value != _shinyProcess.Id)
            {
                _telemetry.Record("shiny_port_taken_after_shutdown", new { port = Port, ownerProcessId = ownerPid.Value });
                return;
            }
            await Task.Delay(100);
        }
        throw new TimeoutException($"The ProteoPostZ loopback listener on port {Port} did not release after its owned process tree exited.");
    }

    private Process CreateRProcess(string script, int? port = null)
    {
        var startInfo = new ProcessStartInfo
        {
            FileName = _rscript,
            WorkingDirectory = _appRoot,
            UseShellExecute = false,
            CreateNoWindow = true,
            RedirectStandardOutput = true,
            RedirectStandardError = true,
            StandardOutputEncoding = Encoding.UTF8,
            StandardErrorEncoding = Encoding.UTF8
        };
        startInfo.ArgumentList.Add("--vanilla");
        startInfo.ArgumentList.Add(script);
        if (port.HasValue)
        {
            startInfo.ArgumentList.Add("--port");
            startInfo.ArgumentList.Add(port.Value.ToString(System.Globalization.CultureInfo.InvariantCulture));
        }
        startInfo.Environment["R_LIBS_USER"] = _rLibrary;
        startInfo.Environment["PROTEOPOSTZ_LOG_DIR"] = _logDirectory;
        startInfo.Environment["PROTEOPOSTZ_RSCRIPT"] = _rscript;
        startInfo.Environment["PROTEOPOSTZ_DESKTOP"] = "1";
        startInfo.Environment["PROTEOPOSTZ_DESKTOP_INSTANCE_PID"] = Environment.ProcessId.ToString();
        string documents = Environment.GetFolderPath(Environment.SpecialFolder.MyDocuments);
        startInfo.Environment["PROTEOPOSTZ_DEFAULT_OUTPUT_DIR"] = string.IsNullOrWhiteSpace(documents)
            ? string.Empty
            : Path.Combine(documents, "ProteoPostZ", "outputs");
        // These Unix locale overrides can leak into R on Windows and break conversion
        // of non-ASCII Windows paths. Keep the parent process untouched; remove them
        // only from the bundled R child environment.
        foreach (string variable in new[] { "LANG", "LC_ALL", "LC_CTYPE", "LC_COLLATE", "LC_MONETARY", "LC_TIME" })
            startInfo.Environment.Remove(variable);
        return new Process { StartInfo = startInfo, EnableRaisingEvents = true };
    }

    private async Task ReadLinesAsync(StreamReader reader, string streamName)
    {
        string fileName = streamName switch
        {
            "dependency-check-stdout" => "dependency-check-stdout.log",
            "dependency-check-stderr" => "dependency-check-stderr.log",
            "dependency-check-fast-stdout" => "dependency-check-fast-stdout.log",
            "dependency-check-fast-stderr" => "dependency-check-fast-stderr.log",
            "shiny-stdout" => "shiny-stdout.log",
            _ => "shiny-stderr.log"
        };
        string path = Path.Combine(_logDirectory, fileName);
        await using var writer = new StreamWriter(new FileStream(path, FileMode.Append, FileAccess.Write, FileShare.ReadWrite), Encoding.UTF8);
        while (await reader.ReadLineAsync() is { } line)
        {
            await _logLock.WaitAsync();
            try { await writer.WriteLineAsync(line); await writer.FlushAsync(); }
            finally { _logLock.Release(); }
        }
    }

    private async Task WaitForOwnedHttpServiceAsync(CancellationToken cancellationToken)
    {
        using var handler = new HttpClientHandler { UseProxy = false, AllowAutoRedirect = false };
        using var client = new HttpClient(handler) { Timeout = TimeSpan.FromSeconds(2) };
        var deadline = Stopwatch.StartNew();
        while (deadline.Elapsed < TimeSpan.FromMinutes(3))
        {
            cancellationToken.ThrowIfCancellationRequested();
            if (_shinyProcess is null || _shinyProcess.HasExited)
                throw new InvalidOperationException("The ProteoPostZ Shiny process exited before its HTTP service became ready.");

            int? ownerPid = GetLoopbackListenerOwner(Port);
            if (ownerPid.HasValue && ownerPid.Value != _shinyProcess.Id)
                throw new InvalidOperationException($"Loopback port {Port} became occupied by process {ownerPid.Value}; ProteoPostZ will not connect to that service.");

            if (ownerPid == _shinyProcess.Id)
            {
                try
                {
                    using var response = await client.GetAsync(AppUri, cancellationToken);
                    if (response.StatusCode == HttpStatusCode.OK &&
                        response.Content.Headers.ContentType?.MediaType?.Contains("html", StringComparison.OrdinalIgnoreCase) == true)
                    {
                        string html = await response.Content.ReadAsStringAsync(cancellationToken);
                        if (html.Contains("shiny", StringComparison.OrdinalIgnoreCase))
                        {
                            if (GetLoopbackListenerOwner(Port) != _shinyProcess.Id)
                                throw new InvalidOperationException("The selected loopback port changed owners during readiness verification.");
                            _telemetry.Record("shiny_http_ready", new { port = Port, processId = _shinyProcess.Id, statusCode = (int)response.StatusCode, htmlBytes = html.Length });
                            return;
                        }
                    }
                }
                catch (HttpRequestException) { }
                catch (TaskCanceledException) when (!cancellationToken.IsCancellationRequested) { }
            }
            await Task.Delay(150, cancellationToken);
        }
        throw new TimeoutException($"ProteoPostZ did not return a ready Shiny page on its owned loopback port {Port} within three minutes.");
    }

    private static int ReserveLoopbackPort()
    {
        using var listener = new TcpListener(IPAddress.Loopback, 0);
        listener.Start();
        int port = ((IPEndPoint)listener.LocalEndpoint).Port;
        listener.Stop();
        return port;
    }

    private static int? GetLoopbackListenerOwner(int port)
    {
        const int afInet = 2;
        const int tcpTableOwnerPidListener = 3;
        int size = 0;
        _ = GetExtendedTcpTable(IntPtr.Zero, ref size, true, afInet, tcpTableOwnerPidListener, 0);
        if (size <= sizeof(uint)) return null;
        IntPtr table = Marshal.AllocHGlobal(size);
        try
        {
            uint result = GetExtendedTcpTable(table, ref size, true, afInet, tcpTableOwnerPidListener, 0);
            if (result != 0) return null;
            int count = Marshal.ReadInt32(table);
            const int rowSize = 24;
            uint loopback = BitConverter.ToUInt32(IPAddress.Loopback.GetAddressBytes());
            for (int i = 0; i < count; i++)
            {
                IntPtr row = IntPtr.Add(table, sizeof(uint) + i * rowSize);
                uint localAddress = unchecked((uint)Marshal.ReadInt32(row, 4));
                uint rawPort = unchecked((uint)Marshal.ReadInt32(row, 8));
                int localPort = (ushort)IPAddress.NetworkToHostOrder(unchecked((short)(rawPort & 0xffff)));
                int ownerPid = Marshal.ReadInt32(row, 20);
                if (localPort == port && (localAddress == loopback || localAddress == 0))
                    return ownerPid;
            }
            return null;
        }
        finally { Marshal.FreeHGlobal(table); }
    }

    private static string FindAppRoot(string start)
    {
        DirectoryInfo? directory = new(start);
        while (directory is not null)
        {
            if (Directory.Exists(Path.Combine(directory.FullName, "app", "R")) &&
                Directory.Exists(Path.Combine(directory.FullName, "portable")))
                return directory.FullName;
            directory = directory.Parent;
        }
        throw new DirectoryNotFoundException("Cannot locate the ProteoPostZ application folders (app/R and portable). Restore the complete application bundle.");
    }

    private static int? SafeExitCode(Process? process)
    {
        try { return process?.ExitCode; } catch { return null; }
    }
    private static int? SafeId(Process process)
    {
        try { return process.Id; } catch { return null; }
    }

    [DllImport("iphlpapi.dll", SetLastError = true)]
    private static extern uint GetExtendedTcpTable(IntPtr tcpTable, ref int size, bool order, int addressFamily, int tableClass, uint reserved);

    public void Dispose()
    {
        _logLock.Dispose();
        _shinyProcess?.Dispose();
    }
}
