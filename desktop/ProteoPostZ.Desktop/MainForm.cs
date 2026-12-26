using Microsoft.Web.WebView2.Core;
using Microsoft.Web.WebView2.WinForms;
using System.Diagnostics;
using System.Net;
using System.Text.Json;

namespace ProteoPostZ.Desktop;

internal sealed class MainForm : Form
{
    private readonly StartupTelemetry _telemetry;
    private readonly ShinyHost _host;
    private readonly bool _forceFullDependencyCheck;
    private readonly WebView2 _webView = new() { Dock = DockStyle.Fill, Visible = false };
    private readonly Label _status = new()
    {
        Dock = DockStyle.Fill,
        TextAlign = ContentAlignment.MiddleCenter,
        Font = new Font("Arial", 13f),
        ForeColor = Color.FromArgb(55, 65, 81),
        Text = "Starting ProteoPostZ…"
    };
    private readonly Panel _loading = new() { Dock = DockStyle.Fill, BackColor = Color.FromArgb(248, 250, 252) };
    private readonly CancellationTokenSource _lifetime = new();
    private bool _startupStarted;
    private bool _closeRequested;
    private bool _shutdownComplete;
    private bool _nativeDialogOpen;
    private bool _shinyBusy;
    private Task? _startupTask;
    private Uri? _allowedUri;

    public MainForm(StartupTelemetry telemetry, bool forceFullDependencyCheck)
    {
        _telemetry = telemetry;
        _forceFullDependencyCheck = forceFullDependencyCheck;
        _host = new ShinyHost(telemetry);
        Text = "ProteoPostZ V2.3.0";
        Icon = Icon.ExtractAssociatedIcon(Application.ExecutablePath);
        StartPosition = FormStartPosition.CenterScreen;
        MinimumSize = new Size(900, 600);
        Size = new Size(1450, 940);
        BackColor = Color.White;
        _loading.Controls.Add(_status);
        Controls.Add(_webView);
        Controls.Add(_loading);

        Shown += async (_, _) =>
        {
            _telemetry.Record("first_window_shown");
            if (!_startupStarted)
            {
                _startupStarted = true;
                _startupTask = StartApplicationAsync();
                await _startupTask;
            }
        };
        FormClosing += OnFormClosing;
        _webView.NavigationStarting += OnNavigationStarting;
        _webView.NavigationCompleted += OnNavigationCompleted;
        _webView.CoreWebView2InitializationCompleted += OnWebViewInitializationCompleted;
    }

    private async Task StartApplicationAsync()
    {
        try
        {
            _status.Text = "Checking the bundled Portable R environment…";
            await _host.StartAsync(_lifetime.Token, _forceFullDependencyCheck);
            _lifetime.Token.ThrowIfCancellationRequested();
            _allowedUri = _host.AppUri;

            CoreWebView2Environment environment = await CreateWebViewEnvironmentAsync();
            _lifetime.Token.ThrowIfCancellationRequested();
            await StartupWait.RunAsync(_webView.EnsureCoreWebView2Async(environment), _lifetime.Token, TimeSpan.FromSeconds(30));
            _lifetime.Token.ThrowIfCancellationRequested();
            _webView.CoreWebView2.Settings.AreDefaultContextMenusEnabled = true;
            _webView.CoreWebView2.Settings.AreDevToolsEnabled = false;
            _webView.CoreWebView2.NewWindowRequested += (_, e) => e.Handled = true;
            _webView.CoreWebView2.WebMessageReceived += OnWebMessageReceived;
            string origin = $"http://127.0.0.1:{_host.Port}";
            string bridgeScript = $$"""
                (() => {
                  const allowedOrigin = '{{origin}}';
                  if (location.origin !== allowedOrigin || !window.chrome || !window.chrome.webview) {
                    document.addEventListener('DOMContentLoaded', () => document.querySelectorAll('.native-browse').forEach(x => x.remove()), { once: true });
                    return;
                  }
                  let requestNumber = 0;
                  const post = message => window.chrome.webview.postMessage(message);
                  const sendActivity = busy => post({ type: 'activity', busy: Boolean(busy) });
                  const bindActivityEvents = () => {
                    if (!window.jQuery) return false;
                    window.jQuery(document)
                      .on('shiny:busy.proteopostzDesktop', () => sendActivity(true))
                      .on('shiny:idle.proteopostzDesktop', () => sendActivity(false))
                      .on('shiny:connected.proteopostzDesktop', () => sendActivity(false));
                    return true;
                  };
                  if (!bindActivityEvents()) {
                    const activityTimer = setInterval(() => {
                      if (bindActivityEvents()) clearInterval(activityTimer);
                    }, 50);
                    setTimeout(() => clearInterval(activityTimer), 10000);
                  }
                  window.chrome.webview.addEventListener('message', event => {
                    const message = event.data;
                    if (!message || message.type !== 'browse_result' || typeof message.requestId !== 'string') return;
                    if (message.cancelled !== true && typeof message.path === 'string') {
                      const inputId = message.kind === 'file' ? 'file_path' : message.kind === 'folder' ? 'outdir' : null;
                      const input = inputId && document.getElementById(inputId);
                      if (input) {
                        input.value = message.path;
                        input.dispatchEvent(new Event('input', { bubbles: true }));
                        input.dispatchEvent(new Event('change', { bubbles: true }));
                      }
                      if (inputId && window.Shiny && window.Shiny.setInputValue)
                        window.Shiny.setInputValue(inputId, message.path, { priority: 'event' });
                    }
                  });
                  document.addEventListener('click', event => {
                    const button = event.target.closest('#native_browse_file, #native_browse_folder');
                    if (!button) return;
                    event.preventDefault();
                    event.stopPropagation();
                    const kind = button.id === 'native_browse_file' ? 'file' : 'folder';
                    const input = document.getElementById(kind === 'file' ? 'file_path' : 'outdir');
                    post({ type: 'browse_request', kind, requestId: `browse-${Date.now()}-${++requestNumber}`, currentPath: input ? input.value : '' });
                  }, true);
                })();
                """;
            await StartupWait.RunAsync(_webView.CoreWebView2.AddScriptToExecuteOnDocumentCreatedAsync(bridgeScript), _lifetime.Token, TimeSpan.FromSeconds(30));
            _lifetime.Token.ThrowIfCancellationRequested();
            _webView.CoreWebView2.Navigate(_host.AppUri.ToString());
        }
        catch (OperationCanceledException) when (_lifetime.IsCancellationRequested) { }
        catch (Exception ex)
        {
            _telemetry.Record("startup_failed", new { error = ex.ToString() });
            try { await _host.StopAsync(); } catch (Exception stopError) { _telemetry.Record("startup_cleanup_failed", new { error = stopError.ToString() }); }
            if (_closeRequested || _lifetime.IsCancellationRequested) return;
            _status.Text = "ProteoPostZ could not start.\r\n\r\n" + ex.Message + "\r\n\r\nDiagnostics: " + _telemetry.LogPath;
            MessageBox.Show(this,
                "ProteoPostZ could not start.\r\n\r\n" + ex.Message + "\r\n\r\nStartup and R logs are saved under %LOCALAPPDATA%\\ProteoPostZ\\logs.",
                "ProteoPostZ startup error",
                MessageBoxButtons.OK,
                MessageBoxIcon.Error);
        }
    }

    private async Task<CoreWebView2Environment> CreateWebViewEnvironmentAsync()
    {
        _telemetry.Record("webview2_environment_begin");
        string userData = Path.Combine(
            Environment.GetFolderPath(Environment.SpecialFolder.LocalApplicationData),
            "ProteoPostZ", "WebView2");
        Directory.CreateDirectory(userData);
        CoreWebView2Environment environment = await StartupWait.RunAsync(CoreWebView2Environment.CreateAsync(
            browserExecutableFolder: null,
            userDataFolder: userData), _lifetime.Token, TimeSpan.FromSeconds(30));
        _telemetry.Record("webview2_runtime_detected", new { version = environment.BrowserVersionString, userDataFolder = userData });
        return environment;
    }

    private void OnWebViewInitializationCompleted(object? sender, CoreWebView2InitializationCompletedEventArgs e)
    {
        if (!e.IsSuccess)
            _telemetry.Record("webview2_initialization_failed", new { error = e.InitializationException?.ToString() });
    }

    private void OnNavigationStarting(object? sender, CoreWebView2NavigationStartingEventArgs e)
    {
        if (!Uri.TryCreate(e.Uri, UriKind.Absolute, out Uri? uri) ||
            _allowedUri is null || uri.Scheme != Uri.UriSchemeHttp ||
            uri.Host != IPAddress.Loopback.ToString() || uri.Port != _allowedUri.Port)
            e.Cancel = true;
    }

    private void OnWebMessageReceived(object? sender, CoreWebView2WebMessageReceivedEventArgs e)
    {
        if (!IsTrustedPage(e.Source) || _shutdownComplete) return;
        try
        {
            using JsonDocument document = JsonDocument.Parse(e.WebMessageAsJson, new JsonDocumentOptions { MaxDepth = 8 });
            JsonElement root = document.RootElement;
            if (root.ValueKind != JsonValueKind.Object || !root.TryGetProperty("type", out JsonElement typeElement) || typeElement.ValueKind != JsonValueKind.String)
                return;

            string? type = typeElement.GetString();
            if (type == "activity")
            {
                if (root.TryGetProperty("busy", out JsonElement busy) && (busy.ValueKind == JsonValueKind.True || busy.ValueKind == JsonValueKind.False))
                {
                    bool currentBusy = busy.GetBoolean();
                    if (_shinyBusy != currentBusy)
                        _telemetry.Record("shiny_activity", new { busy = currentBusy });
                    _shinyBusy = currentBusy;
                }
                return;
            }

            if (type != "browse_request" || _nativeDialogOpen ||
                !root.TryGetProperty("kind", out JsonElement kindElement) || kindElement.ValueKind != JsonValueKind.String ||
                !root.TryGetProperty("requestId", out JsonElement requestElement) || requestElement.ValueKind != JsonValueKind.String ||
                !root.TryGetProperty("currentPath", out JsonElement pathElement) || pathElement.ValueKind != JsonValueKind.String)
                return;

            string? kind = kindElement.GetString();
            string? requestId = requestElement.GetString();
            string? currentPath = pathElement.GetString();
            if (kind is not ("file" or "folder") || string.IsNullOrWhiteSpace(requestId) || requestId.Length > 80 ||
                currentPath is null || currentPath.Length > 32767 || currentPath.IndexOf('\0') >= 0)
                return;

            _nativeDialogOpen = true;
            string? selectedPath = null;
            try
            {
                if (kind == "file")
                {
                    using var dialog = new OpenFileDialog
                    {
                        Title = "Select a ProteoPostZ input file",
                        Filter = "Supported result files (*.csv;*.tsv;*.txt)|*.csv;*.tsv;*.txt|CSV files (*.csv)|*.csv|TSV files (*.tsv)|*.tsv|Text files (*.txt)|*.txt|All files (*.*)|*.*",
                        CheckFileExists = true,
                        CheckPathExists = true,
                        Multiselect = false,
                        RestoreDirectory = true
                    };
                    string initialDirectory = InitialDirectoryFromPath(currentPath, filePathMayExist: true);
                    if (initialDirectory.Length > 0) dialog.InitialDirectory = initialDirectory;
                    if (dialog.ShowDialog(this) == DialogResult.OK) selectedPath = dialog.FileName;
                }
                else
                {
                    using var dialog = new FolderBrowserDialog
                    {
                        Description = "Select or create a ProteoPostZ output folder",
                        ShowNewFolderButton = true,
                        UseDescriptionForTitle = true
                    };
                    string initialDirectory = InitialDirectoryFromPath(currentPath, filePathMayExist: false);
                    if (initialDirectory.Length > 0) dialog.InitialDirectory = initialDirectory;
                    if (dialog.ShowDialog(this) == DialogResult.OK) selectedPath = dialog.SelectedPath;
                }
            }
            catch (Exception ex)
            {
                MessageBox.Show(this,
                    "The Windows path chooser could not be opened.\r\n\r\n" + ex.Message,
                    "ProteoPostZ path chooser error",
                    MessageBoxButtons.OK,
                    MessageBoxIcon.Error);
            }
            finally { _nativeDialogOpen = false; }

            _webView.CoreWebView2?.PostWebMessageAsJson(JsonSerializer.Serialize(new
            {
                type = "browse_result",
                kind,
                requestId,
                path = selectedPath,
                cancelled = selectedPath is null
            }));
        }
        catch (JsonException) { }
        catch (InvalidOperationException) { }
    }

    private bool IsTrustedPage(string source)
    {
        if (_allowedUri is null || !Uri.TryCreate(source, UriKind.Absolute, out Uri? uri)) return false;
        if (_webView.CoreWebView2 is null || !Uri.TryCreate(_webView.CoreWebView2.Source, UriKind.Absolute, out Uri? current)) return false;
        return uri.Scheme == Uri.UriSchemeHttp && current.Scheme == Uri.UriSchemeHttp &&
            string.Equals(uri.Host, IPAddress.Loopback.ToString(), StringComparison.OrdinalIgnoreCase) &&
            uri.Port == _allowedUri.Port && current.Port == _allowedUri.Port &&
            uri.AbsolutePath == "/" && current.AbsolutePath == "/" &&
            string.IsNullOrEmpty(uri.Query) && string.IsNullOrEmpty(current.Query);
    }

    private static string InitialDirectoryFromPath(string path, bool filePathMayExist)
    {
        if (string.IsNullOrWhiteSpace(path)) return string.Empty;
        try
        {
            string candidate = Path.GetFullPath(path.Trim());
            string directory = filePathMayExist && File.Exists(candidate) ? Path.GetDirectoryName(candidate) ?? string.Empty : candidate;
            if (Directory.Exists(directory)) return directory;
            string? parent = Path.GetDirectoryName(directory);
            return parent is not null && Directory.Exists(parent) ? parent : string.Empty;
        }
        catch (Exception ex) when (ex is ArgumentException or IOException or NotSupportedException or PathTooLongException or UnauthorizedAccessException)
        {
            return string.Empty;
        }
    }

    private async void OnNavigationCompleted(object? sender, CoreWebView2NavigationCompletedEventArgs e)
    {
        _telemetry.Record("webview_navigation_completed", new { success = e.IsSuccess, webErrorStatus = e.WebErrorStatus.ToString() });
        if (!e.IsSuccess)
        {
            _status.Text = "The local ProteoPostZ page could not be displayed.\r\nDiagnostics: " + _telemetry.LogPath;
            _loading.Visible = true;
            return;
        }

        try
        {
            var watch = Stopwatch.StartNew();
            while (watch.Elapsed < TimeSpan.FromMinutes(2) && !_lifetime.IsCancellationRequested)
            {
                if (_webView.CoreWebView2 is null) return;
                string result = await StartupWait.RunAsync(_webView.ExecuteScriptAsync(
                    "Boolean(document.readyState === 'complete' && document.querySelector('nav') && window.Shiny && window.Shiny.shinyapp && window.Shiny.shinyapp.isConnected())"),
                    _lifetime.Token, TimeSpan.FromSeconds(10));
                if (result == "true")
                {
                    double usableMs = _telemetry.ElapsedMilliseconds;
                    _telemetry.Record("shiny_frontend_usable", new { appRoot = _host.AppRoot, port = _host.Port, processId = _host.Process?.Id, startupToUsableMilliseconds = Math.Round(usableMs, 3) });
                    _webView.Visible = true;
                    _loading.Visible = false;
                    return;
                }
                await Task.Delay(200, _lifetime.Token);
            }
            if (!_lifetime.IsCancellationRequested)
                throw new TimeoutException("The Shiny page loaded but did not reach its connected, interactive state within two minutes.");
        }
        catch (OperationCanceledException) when (_lifetime.IsCancellationRequested) { }
        catch (Exception ex)
        {
            if (_lifetime.IsCancellationRequested) return;
            _telemetry.Record("frontend_ready_failed", new { error = ex.ToString() });
            _status.Text = "ProteoPostZ loaded but did not become ready.\r\n" + ex.Message + "\r\nDiagnostics: " + _telemetry.LogPath;
            _loading.Visible = true;
        }
    }

    private async void OnFormClosing(object? sender, FormClosingEventArgs e)
    {
        if (_shutdownComplete) return;
        e.Cancel = true;
        if (_closeRequested) return;
        if (_shinyBusy)
        {
            DialogResult choice = MessageBox.Show(this,
                "An analysis or output operation is still running. Closing now will stop it and may leave its current output incomplete. Do you want to close ProteoPostZ?",
                "ProteoPostZ is busy",
                MessageBoxButtons.YesNo,
                MessageBoxIcon.Warning,
                MessageBoxDefaultButton.Button2);
            if (choice != DialogResult.Yes) return;
        }
        _closeRequested = true;
        _lifetime.Cancel();
        _status.Text = "Closing ProteoPostZ…";
        try
        {
            if (_startupTask is not null) await _startupTask;
            await RequestShinyExitAsync();
            await _host.StopAsync();
        }
        finally
        {
            _host.Dispose();
            _lifetime.Dispose();
            _shutdownComplete = true;
            BeginInvoke(Close);
        }
    }

    private async Task RequestShinyExitAsync()
    {
        try
        {
            var webView = _webView.CoreWebView2;
            var process = _host.Process;
            if (webView is null || process is null || process.HasExited || !IsTrustedPage(webView.Source)) return;
            string sent = await webView.ExecuteScriptAsync("""
                (() => {
                  if (!window.Shiny?.shinyapp?.isConnected()) return false;
                  Shiny.setInputValue('exit_app', Date.now(), {priority: 'event'});
                  return true;
                })()
                """).WaitAsync(TimeSpan.FromSeconds(2));
            if (sent == "true") await process.WaitForExitAsync().WaitAsync(TimeSpan.FromSeconds(4));
        }
        catch (Exception ex)
        {
            // The existing owned-process shutdown remains available if Shiny cannot respond.
            _telemetry.Record("shiny_graceful_exit_unavailable", new { error = ex.Message });
        }
    }
}
