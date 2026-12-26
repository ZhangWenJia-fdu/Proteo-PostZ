using System.Diagnostics;
using System.Text.Json;

namespace ProteoPostZ.Desktop;

internal sealed class StartupTelemetry
{
    private readonly Stopwatch _clock = Stopwatch.StartNew();
    private readonly object _sync = new();
    private readonly string _logPath;

    public StartupTelemetry()
    {
        string logDirectory = Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "ProteoPostZ", "logs");
        Directory.CreateDirectory(logDirectory);
        _logPath = Path.Combine(logDirectory, $"startup-{DateTime.UtcNow:yyyyMMdd-HHmmss-fff}-{Environment.ProcessId}.jsonl");
        Record("test_context", new
        {
            os = Environment.OSVersion.VersionString,
            processArchitecture = System.Runtime.InteropServices.RuntimeInformation.ProcessArchitecture.ToString(),
            exe = Environment.ProcessPath,
            osFileCache = "not controlled; cold/warm OS state unknown",
            networkMode = "loopback only; application startup performs no package installation or network lookup",
            logPath = _logPath
        });
    }

    public string LogPath => _logPath;
    public double ElapsedMilliseconds => _clock.Elapsed.TotalMilliseconds;

    public void Record(string name, object? details = null)
    {
        var entry = new
        {
            utc = DateTimeOffset.UtcNow,
            elapsed_ms = Math.Round(_clock.Elapsed.TotalMilliseconds, 3),
            event_name = name,
            details
        };
        string line = JsonSerializer.Serialize(entry);
        lock (_sync) File.AppendAllText(_logPath, line + Environment.NewLine);
    }
}
