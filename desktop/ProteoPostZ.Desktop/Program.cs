using System.Threading;
using System.Windows.Forms;

namespace ProteoPostZ.Desktop;

internal static class Program
{
    [STAThread]
    private static void Main(string[] args)
    {
        using var instance = new Mutex(initiallyOwned: true, @"Local\ProteoPostZ.Desktop.V2.2", out bool firstInstance);
        if (!firstInstance)
        {
            MessageBox.Show(
                "ProteoPostZ is already running for this Windows user.",
                "ProteoPostZ",
                MessageBoxButtons.OK,
                MessageBoxIcon.Information);
            return;
        }

        Application.SetHighDpiMode(HighDpiMode.PerMonitorV2);
        Application.EnableVisualStyles();
        Application.SetCompatibleTextRenderingDefault(false);

        var telemetry = new StartupTelemetry();
        telemetry.Record("exe_entry", new { processId = Environment.ProcessId });
        bool forceFullDependencyCheck = args.Contains("--diagnose-dependencies", StringComparer.OrdinalIgnoreCase);
        telemetry.Record("dependency_diagnostic_mode", new { forceFullDependencyCheck });
        try { Application.Run(new MainForm(telemetry, forceFullDependencyCheck)); }
        catch (Exception ex)
        {
            telemetry.Record("desktop_initialization_failed", new { error = ex.ToString() });
            MessageBox.Show("ProteoPostZ could not start.\r\n\r\n" + ex.Message + "\r\n\r\nDiagnostics: " + telemetry.LogPath,
                "ProteoPostZ startup error", MessageBoxButtons.OK, MessageBoxIcon.Error);
        }
    }
}
