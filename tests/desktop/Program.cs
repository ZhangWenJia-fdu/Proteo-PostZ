using System.Diagnostics;
using System.Reflection;
using System.Text.Json;
using ProteoPostZ.Desktop;

// In-process lifecycle tests, not external UI automation. Run only below an
// isolated application fixture; the production bundle must not be modified.
internal static class ReliabilityTests
{
    [STAThread]
    private static int Main(string[] args)
    {
        try
        {
            string mode = args[0];
            if (mode == "waits")
            {
                TestWaits().GetAwaiter().GetResult();
                Console.WriteLine("PASS " + mode);
                return 0;
            }

            var telemetry = new StartupTelemetry();
            Console.WriteLine(telemetry.LogPath);
            if (mode == "checker-timeout") TestCheckerTimeout(telemetry).GetAwaiter().GetResult();
            else if (mode == "seed")
            {
                using var host = new ShinyHost(telemetry);
                var method = typeof(ShinyHost).GetMethod("RunDependencyCheckAsync", BindingFlags.NonPublic | BindingFlags.Instance)!;
                var task = (Task<int>)method.Invoke(host, [Path.Combine(host.AppRoot, "check_dependencies.R"), "test-cache-seed",
                    StartupIdentity.Compute(host.AppRoot, Environment.ProcessPath!), CancellationToken.None, TimeSpan.FromSeconds(60)])!;
                if (task.GetAwaiter().GetResult() != 0) throw new Exception("Seed check failed");
            }
            else if (mode == "missing")
            {
                using var host = new ShinyHost(telemetry);
                try { host.StartAsync(CancellationToken.None).GetAwaiter().GetResult(); throw new Exception("Expected startup failure"); }
                catch (Exception ex) when (ex is FileNotFoundException or InvalidOperationException)
                {
                    Console.WriteLine(ex.Message);
                    if (!ex.Message.Contains(args[1], StringComparison.OrdinalIgnoreCase)) throw;
                    host.StopAsync().GetAwaiter().GetResult();
                }
            }
            else
            {
                Application.SetHighDpiMode(HighDpiMode.PerMonitorV2);
                Application.EnableVisualStyles();
                using var form = new MainForm(telemetry, forceFullDependencyCheck: mode == "dependency_check_begin");
                using var timer = new System.Windows.Forms.Timer { Interval = 25 };
                var watch = Stopwatch.StartNew();
                bool closeCalled = false;
                timer.Tick += (_, _) =>
                {
                    string log = File.ReadAllText(telemetry.LogPath);
                    if (!closeCalled && log.Contains("\"event_name\":\"" + mode + "\""))
                    {
                        closeCalled = true;
                        telemetry.Record("test_form_close_called", new { target = mode });
                        form.Close();
                    }
                    if (watch.Elapsed > TimeSpan.FromSeconds(90))
                        throw new TimeoutException("Lifecycle did not complete: " + mode);
                };
                timer.Start();
                Application.Run(form);
                if (!closeCalled) throw new Exception("Closed before target event: " + mode);
                Console.WriteLine(JsonSerializer.Serialize(new { mode, closed = true, elapsed_ms = watch.Elapsed.TotalMilliseconds }));
            }
            Console.WriteLine("PASS " + mode);
            return 0;
        }
        catch (Exception ex) { Console.Error.WriteLine(ex); return 1; }
    }

    private static async Task TestWaits()
    {
        if (await StartupWait.RunAsync(Task.FromResult(7), CancellationToken.None, TimeSpan.FromSeconds(1)) != 7)
            throw new Exception("Completed result changed");
        var pending = new TaskCompletionSource<int>();
        var watch = Stopwatch.StartNew();
        try { await StartupWait.RunAsync(pending.Task, CancellationToken.None, TimeSpan.FromMilliseconds(100)); throw new Exception("Timeout missing"); }
        catch (TimeoutException) { }
        using var cancellation = new CancellationTokenSource(100);
        try { await StartupWait.RunAsync(pending.Task, cancellation.Token, TimeSpan.FromSeconds(30)); throw new Exception("Cancellation missing"); }
        catch (OperationCanceledException) when (cancellation.IsCancellationRequested) { }
        pending.SetException(new InvalidOperationException("Synthetic late native failure"));
        var pendingVoid = new TaskCompletionSource();
        try { await StartupWait.RunAsync(pendingVoid.Task, CancellationToken.None, TimeSpan.FromMilliseconds(100)); throw new Exception("Void timeout missing"); }
        catch (TimeoutException) { }
        pendingVoid.SetResult();
        if (watch.Elapsed > TimeSpan.FromSeconds(3)) throw new Exception("Wait was not bounded");
        Console.WriteLine("Completed, hung generic/non-generic, cancellation and late fault paths passed");
    }

    private static async Task TestCheckerTimeout(StartupTelemetry telemetry)
    {
        using var host = new ShinyHost(telemetry);
        var method = typeof(ShinyHost).GetMethod("RunDependencyCheckAsync", BindingFlags.NonPublic | BindingFlags.Instance)!;
        string script = Path.Combine(host.AppRoot, "sleep.R");
        var task = (Task<int>)method.Invoke(host, [script, "test-checker-timeout", "isolated-timeout", CancellationToken.None, TimeSpan.FromMilliseconds(500)])!;
        try { await task; throw new Exception("Checker timeout missing"); }
        catch (TimeoutException ex) { Console.WriteLine(ex.Message); }
        string log = File.ReadAllText(telemetry.LogPath);
        if (!log.Contains("dependency_check_process_stopped")) throw new Exception("Checker cleanup not confirmed");
    }
}
