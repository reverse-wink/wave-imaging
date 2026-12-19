$targets = @(
    "src\wave_imaging\grid.py",
    "src\wave_imaging\waves.py",
    "src\wave_imaging\forward\circle.py",
    "src\wave_imaging\forward\tissue.py",
    "src\wave_imaging\inverse\reconstruction.py",
    "src\wave_imaging\inverse\regularization.py",
    "src\wave_imaging\inverse\sampling.py",
    "src\wave_imaging\inverse\ugp_diagnostics.py"
)

foreach ($path in $targets) {
    if (Test-Path $path) {
        Write-Output "===== $path ====="
        Get-Content $path
    } else {
        Write-Output "===== MISSING: $path ====="
    }
}
