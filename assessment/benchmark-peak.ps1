# Run from the checkout using a Julia project containing registered ConScape.
# Each process reports three timings after an 8 x 8 warm-up. The process peak
# includes the compiler, runtime and all three solves.
param(
    [Parameter(Mandatory)][string]$Baseline,
    [string]$Julia = "julia.exe"
)
$ErrorActionPreference = "Stop"
$roots = [ordered]@{
    before = (Resolve-Path -LiteralPath $Baseline).Path
    after = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot "..")).Path
}
$logs = New-Item -ItemType Directory -Path (Join-Path $env:TEMP ([guid]::NewGuid().ToString()))
$results = foreach ($label in $roots.Keys) {
    $root = $roots[$label]
    $driver = Join-Path $root "inst/examples/benchmark_julia.jl"
    $arguments = @("--startup-file=no", "--threads=1", ('"' + $driver + '"'),
                   ('"' + $root + '"'), 80, 1, "streamed", 1, 3, 128)
    $out = Join-Path $logs.FullName "peak-$label.csv"
    $err = Join-Path $logs.FullName "peak-$label.stderr"
    $process = Start-Process -FilePath $Julia -ArgumentList $arguments -WindowStyle Hidden `
        -PassThru -RedirectStandardOutput $out -RedirectStandardError $err
    $peak = 0L
    while (-not $process.HasExited) {
        $process.Refresh()
        $peak = [Math]::Max($peak, $process.PeakWorkingSet64)
        Start-Sleep -Milliseconds 100
    }
    $process.WaitForExit()
    if ($process.ExitCode -ne 0) { throw "Julia failed. See $err" }
    Get-Content -LiteralPath $out | Where-Object { $_ -notmatch "^#" } | ConvertFrom-Csv |
        Select-Object @{Name="version"; Expression={$label}}, *,
                      @{Name="process_peak_MB"; Expression={[Math]::Round($peak / 1e6, 3)}}
}
$results | ConvertTo-Csv -NoTypeInformation
