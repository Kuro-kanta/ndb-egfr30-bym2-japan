param(
    [switch]$CheckOnly,
    [switch]$KeepCache,
    [string]$Ref = '',
    [string]$Rscript = ''
)
# 尿蛋白2+以上版の追加モデル（臨床除外4本＋未調整16本＋参照C4/C4i。参照は ../main_analysis の主分析）を推定する。
#   .\run_extra.ps1              推定・検査・比較表まで
#   .\run_extra.ps1 -CheckOnly   推定せず検査だけ
#   .\run_extra.ps1 -KeepCache   推定オブジェクト（RDS、約13MB×22本）を残す
#   .\run_extra.ps1 -Ref <E1キットの runs 下のフォルダ名>   参照する主分析の実行を指定（既定は完了済みの最新）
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
    throw 'Rscript.exe が見つかりません。-Rscript で絶対パスを指定してください。'
}
# 日本語のパスを Rscript に正しく渡すため、E1 キットの launch.ps1 と同じロケール設定にする
$localeNames = @('LC_ALL', 'LANG', 'LC_CTYPE')
$previousLocale = @{}
foreach ($localeName in $localeNames) {
    $previousLocale[$localeName] = [Environment]::GetEnvironmentVariable($localeName, 'Process')
}
try {
    $env:LC_ALL = 'Japanese_Japan.utf8'
    $env:LC_CTYPE = 'Japanese_Japan.utf8'
    $env:LANG = 'ja_JP.UTF-8'
    $runArgs = @()
    if ($CheckOnly) { $runArgs += '--check-only' }
    if ($KeepCache) { $runArgs += '--keep-cache' }
    if ($Ref) { $runArgs += "--ref=$Ref" }
    & $Rscript '--vanilla' (Join-Path $PSScriptRoot '00_run_extra.R') @runArgs
    if ($LASTEXITCODE -ne 0) { throw "R が終了コード $LASTEXITCODE で止まりました" }
}
finally {
    foreach ($localeName in $localeNames) {
        [Environment]::SetEnvironmentVariable($localeName, $previousLocale[$localeName], 'Process')
    }
}
