namespace ProteoPostZ.Desktop;

internal static class StartupWait
{
    // WebView2 operations have no native cancellation API. Stop awaiting them on
    // close/timeout, and observe any eventual failure after the form is disposed.
    internal static async Task<T> RunAsync<T>(Task<T> operation, CancellationToken cancellationToken, TimeSpan timeout)
    {
        try { return await operation.WaitAsync(timeout, cancellationToken); }
        catch
        {
            _ = operation.ContinueWith(task => { _ = task.Exception; },
                CancellationToken.None, TaskContinuationOptions.OnlyOnFaulted | TaskContinuationOptions.ExecuteSynchronously,
                TaskScheduler.Default);
            throw;
        }
    }

    internal static async Task RunAsync(Task operation, CancellationToken cancellationToken, TimeSpan timeout)
    {
        await RunAsync(CompleteAsync(operation), cancellationToken, timeout);
    }

    private static async Task<bool> CompleteAsync(Task operation)
    {
        await operation;
        return true;
    }
}
