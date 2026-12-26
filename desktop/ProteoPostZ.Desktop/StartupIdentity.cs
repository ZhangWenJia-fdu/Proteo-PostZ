using System.Security.Cryptography;
using System.Text;

namespace ProteoPostZ.Desktop;

internal static class StartupIdentity
{
    internal static readonly string[] RequiredRSourceFiles =
    [
        "app/R/analysis_core.R",
        "app/R/dependencies.R",
        "app/R/import_io.R",
        "app/R/qualitative_analysis.R",
        "app/R/preprocessing.R",
        "app/R/sample_design.R",
        "app/R/protein_explorer.R",
        "app/R/quantitative_qc.R",
        "app/R/quantitative_analysis.R",
        "app/R/dimension_reduction.R",
        "app/R/differential_model.R",
        "app/R/differential_proda.R",
        "app/R/differential_analysis.R",
        "app/R/differential_multicontrast.R",
        "app/R/heatmap_analysis.R",
        "app/R/ml_analysis.R",
        "app/R/annotation.R",
        "app/R/enrichment_ora.R",
        "app/R/timecourse_worker.R",
        "app/R/trajectory_analysis.R",
        "app/R/reproducibility.R",
        "app/R/ui_helpers.R"
    ];

    private static readonly HashSet<string> WebAssetExtensions = new(StringComparer.OrdinalIgnoreCase)
    {
        ".css", ".html", ".js"
    };

    public static string Compute(string appRoot, string executablePath)
    {
        using IncrementalHash hash = IncrementalHash.CreateHash(HashAlgorithmName.SHA256);
        string[] requiredFiles =
        [
            executablePath,
            typeof(StartupIdentity).Assembly.Location,
            Path.Combine(appRoot, "run_app.R"),
            Path.Combine(appRoot, "check_dependencies.R"),
            Path.Combine(appRoot, "app", "app.R"),
            .. RequiredRSourceFiles.Select(relative => Path.Combine(appRoot, relative))
        ];
        string rSourceDirectory = Path.Combine(appRoot, "app", "R");
        string[] sourceFiles = Directory.EnumerateFiles(rSourceDirectory, "*.R", SearchOption.AllDirectories).ToArray();
        foreach (string required in RequiredRSourceFiles.Select(relative => Path.GetFullPath(Path.Combine(appRoot, relative))))
            if (!sourceFiles.Contains(required, StringComparer.OrdinalIgnoreCase))
                throw new FileNotFoundException("A required ProteoPostZ R module is missing.", required);

        string webDirectory = Path.Combine(appRoot, "app", "www");
        string[] webFiles = Directory.Exists(webDirectory)
            ? Directory.EnumerateFiles(webDirectory, "*", SearchOption.AllDirectories)
                .Where(path => WebAssetExtensions.Contains(Path.GetExtension(path))).ToArray()
            : [];
        string[] files = requiredFiles.Concat(sourceFiles).Concat(webFiles)
            .Distinct(StringComparer.OrdinalIgnoreCase)
            .OrderBy(path => Path.GetRelativePath(appRoot, path), StringComparer.OrdinalIgnoreCase)
            .ToArray();
        foreach (string file in files) AddFile(hash, appRoot, file);

        AddOptionalFile(hash, appRoot, Path.Combine(appRoot, "check_dependencies_fast.R"));

        return Convert.ToHexString(hash.GetHashAndReset());
    }

    private static void AddOptionalFile(IncrementalHash hash, string appRoot, string path)
    {
        string relativePath = Path.GetRelativePath(appRoot, path).Replace(Path.DirectorySeparatorChar, '/');
        hash.AppendData(Encoding.UTF8.GetBytes(relativePath + "\0"));
        if (!File.Exists(path))
        {
            hash.AppendData(Encoding.UTF8.GetBytes("<absent>\0"));
            return;
        }
        using FileStream stream = new(path, FileMode.Open, FileAccess.Read, FileShare.Read);
        byte[] buffer = new byte[64 * 1024];
        int read;
        while ((read = stream.Read(buffer, 0, buffer.Length)) > 0)
            hash.AppendData(buffer, 0, read);
        hash.AppendData(new byte[] { 0 });
    }

    private static void AddFile(IncrementalHash hash, string appRoot, string path)
    {
        if (!File.Exists(path)) throw new FileNotFoundException("A file required to identify this ProteoPostZ build is missing.", path);
        string relativePath = Path.GetRelativePath(appRoot, path).Replace(Path.DirectorySeparatorChar, '/');
        hash.AppendData(Encoding.UTF8.GetBytes(relativePath + "\0"));
        using FileStream stream = new(path, FileMode.Open, FileAccess.Read, FileShare.Read);
        byte[] buffer = new byte[64 * 1024];
        int read;
        while ((read = stream.Read(buffer, 0, buffer.Length)) > 0)
            hash.AppendData(buffer, 0, read);
        hash.AppendData(new byte[] { 0 });
    }
}
