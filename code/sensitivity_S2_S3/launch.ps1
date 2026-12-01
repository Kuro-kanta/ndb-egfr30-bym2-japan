param(
    [ValidateSet('check', 'fit')]
    [string]$Mode = 'check',
    [string]$Resume = '',
    [ValidateSet('both', 'S2', 'S3')]
    [string]$Only = 'both',
    [switch]$NoP0,
    [string]$Rscript = ''
)
$ErrorActionPreference = 'Stop'
if (-not $Rscript) {
    $candidate = Get-Command Rscript.exe -ErrorAction SilentlyContinue
    if ($candidate) { $Rscript = $candidate.Source }
}
if (-not $Rscript) {
    $install = Get-ChildItem -LiteralPath 'C:\Program Files\R' -Directory -ErrorAction SilentlyContinue |
        Sort-Object { [version]($_.Name -replace '^R-', '') } -Descending |
        Select-Object -First 1
    if ($install) { $Rscript = Join-Path $install.FullName 'bin\Rscript.exe' }
}
if (-not $Rscript -or -not (Test-Path -LiteralPath $Rscript)) {
    throw 'Rscript.exe was not found. Set -Rscript to its absolute path.'
}
# Windows R cannot use a LC_ALL=C.UTF-8 setting inherited from the calling shell.
# A UTF-8 Windows locale also preserves Japanese command-line paths.
$localeNames = @('LC_ALL', 'LANG', 'LC_CTYPE')
$previousLocale = @{}
foreach ($localeName in $localeNames) {
    $previousLocale[$localeName] = [Environment]::GetEnvironmentVariable($localeName, 'Process')
}
try {
    $env:LC_ALL = 'Japanese_Japan.utf8'
    $env:LC_CTYPE = 'Japanese_Japan.utf8'
    $env:LANG = 'ja_JP.UTF-8'
    $runArgs = @("--$Mode")
    if ($Resume) { $runArgs += "--resume=$Resume" }
    if ($Only -ne 'both') { $runArgs += "--only=$Only" }
    if ($NoP0) { $runArgs += '--no-p0' }
    & $Rscript '--vanilla' (Join-Path $PSScriptRoot '00_run.R') @runArgs
    if ($LASTEXITCODE -ne 0) { throw "R stopped with exit code $LASTEXITCODE" }
}
finally {
    foreach ($localeName in $localeNames) {
        [Environment]::SetEnvironmentVariable($localeName, $previousLocale[$localeName], 'Process')
    }
}
