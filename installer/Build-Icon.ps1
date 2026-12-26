# User-approved native vector design. No external fonts or image packages.
$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Drawing
$assetRoot = Join-Path (Split-Path $PSScriptRoot -Parent) 'desktop/ProteoPostZ.Desktop/Assets'
$frames = @()
foreach ($size in @(16,24,32,48,64,128,256)) {
    $bitmap = [Drawing.Bitmap]::new($size,$size)
    $graphics = [Drawing.Graphics]::FromImage($bitmap)
    $graphics.SmoothingMode = [Drawing.Drawing2D.SmoothingMode]::AntiAlias
    $graphics.TextRenderingHint = [Drawing.Text.TextRenderingHint]::AntiAliasGridFit
    $graphics.ScaleTransform($size/512.0,$size/512.0)
    $path = [Drawing.Drawing2D.GraphicsPath]::new()
    foreach ($arc in @(@(16,16,180),@(280,16,270),@(280,280,0),@(16,280,90))) { $path.AddArc($arc[0],$arc[1],216,216,$arc[2],90) }
    $path.CloseFigure()
    $blue = [Drawing.SolidBrush]::new([Drawing.ColorTranslator]::FromHtml('#155F83'))
    $cyan = [Drawing.SolidBrush]::new([Drawing.ColorTranslator]::FromHtml('#53D5CF'))
    $graphics.FillPath($blue,$path)
    $large = [Drawing.Font]::new('Arial',264,[Drawing.FontStyle]::Bold,[Drawing.GraphicsUnit]::Pixel)
    $small = [Drawing.Font]::new('Arial',132,[Drawing.FontStyle]::Bold,[Drawing.GraphicsUnit]::Pixel)
    $format = [Drawing.StringFormat]::GenericTypographic.Clone()
    $graphics.DrawString('P',$large,[Drawing.Brushes]::White,102,70,$format)
    $graphics.DrawString('Z',$small,[Drawing.Brushes]::White,286,190,$format)
    $graphics.FillRectangle($cyan,152,365,48,43)
    $graphics.FillRectangle($cyan,232,332,48,76)
    $graphics.FillRectangle($cyan,312,348,48,60)
    $stream = [IO.MemoryStream]::new()
    $bitmap.Save($stream,[Drawing.Imaging.ImageFormat]::Png)
    $frames += ,([pscustomobject]@{size=$size;bytes=$stream.ToArray()})
    if ($size -eq 256) { $bitmap.Save((Join-Path $assetRoot 'ProteoPostZ.png'),[Drawing.Imaging.ImageFormat]::Png) }
    $format.Dispose(); $large.Dispose(); $small.Dispose(); $blue.Dispose(); $cyan.Dispose(); $path.Dispose(); $graphics.Dispose(); $bitmap.Dispose(); $stream.Dispose()
}
$file = [IO.File]::Create((Join-Path $assetRoot 'ProteoPostZ.ico'))
$writer = [IO.BinaryWriter]::new($file)
$writer.Write([uint16]0); $writer.Write([uint16]1); $writer.Write([uint16]$frames.Count)
$offset = 6 + 16*$frames.Count
foreach ($frame in $frames) {
    $dimension = if ($frame.size -eq 256) {0} else {$frame.size}
    $writer.Write([byte]$dimension); $writer.Write([byte]$dimension); $writer.Write([byte]0); $writer.Write([byte]0)
    $writer.Write([uint16]1); $writer.Write([uint16]32); $writer.Write([uint32]$frame.bytes.Length); $writer.Write([uint32]$offset)
    $offset += $frame.bytes.Length
}
foreach ($frame in $frames) { $writer.Write([byte[]]$frame.bytes) }
$writer.Dispose(); $file.Dispose()
