<#
.SYNOPSIS
  Downloads the runtime and the GRCh38 data of DEPICT-GRCh38 from Zenodo into this folder, then runs setup.

.DESCRIPTION
  This folder (the depict_hg38 git repository, or the unzipped software zip) holds the code and documentation. The
  Windows runtime (Python, Java, PLINK, R) and the GRCh38 data are too large for git; they are on Zenodo as zips of
  the same version. This script:
    1. finds the zips of this version (DEPICT_desktop\VERSION.txt) in the Zenodo record named in ZENODO_RECORD.txt;
    2. skips parts that are already installed (MANIFEST.sha256), downloads the others with curl (resumes after an
       interruption) and checks their SHA-256 against the record's SHA256SUMS.txt;
    3. unpacks them into this folder and deletes the zips (-KeepZips keeps them in _downloads\);
    4. runs DEPICT_desktop\scripts\setup_install.py (-SelfTest also runs the example and compares it with the
       reference results; -NoSetup skips this step).
  Use get_data.bat to run it: it starts PowerShell with this script allowed to run.

.PARAMETER Maf
  MAF data set(s) to install: 0.01 (default; closest to the original DEPICT), 0.001, 0.0001, or a comma-separated list.
.PARAMETER AllMaf
  Install all three MAF data sets.
.PARAMETER Record
  Zenodo record to download from: a record number, a DOI (10.5281/zenodo.N) or a record URL. Default: ZENODO_RECORD.txt.
.PARAMETER Source
  A folder that already holds the zips and SHA256SUMS.txt (a local copy of the record); nothing is downloaded.

.EXAMPLE
  .\get_data.bat
.EXAMPLE
  .\get_data.bat -Maf 0.01,0.0001 -SelfTest
.EXAMPLE
  .\get_data.bat -Source D:\zenodo_depict_hg38
#>
[CmdletBinding()]
param(
    [string[]]$Maf = @('0.01'),
    [switch]$AllMaf,
    [string]$Record = '',
    [string]$Source = '',
    [switch]$SelfTest,
    [switch]$NoSetup,
    [switch]$KeepZips,
    [string]$ApiRoot = 'https://zenodo.org'
)
$ErrorActionPreference = 'Stop'
$ProgressPreference = 'SilentlyContinue'      # Invoke-WebRequest is very slow with its progress bar
$Top = $PSScriptRoot
$Dl = Join-Path $Top '_downloads'

function Say([string]$s) { Write-Host $s }
function Fail([string]$s) { Write-Host "ERROR: $s" -ForegroundColor Red; exit 1 }

# ---- version of this folder and the parts it needs
$verFile = Join-Path $Top 'DEPICT_desktop\VERSION.txt'
if (-not (Test-Path -LiteralPath $verFile)) { Fail "$verFile not found: run this script from the depict_hg38 folder" }
$verLine = Get-Content -LiteralPath $verFile -TotalCount 1
if ($verLine -notmatch ' v(\d+\.\d+\.\d+)') { Fail "no version in $verFile" }
$Version = $Matches[1]

$Maf = @($Maf | ForEach-Object { $_ -split ',' } | ForEach-Object { $_.Trim() } | Where-Object { $_ })
if ($AllMaf) { $Maf = @('0.01', '0.001', '0.0001') }
foreach ($m in $Maf) { if ($m -notin @('0.01', '0.001', '0.0001')) { Fail "-Maf ${m}: choose 0.01, 0.001 or 0.0001" } }
$Parts = @('runtime_win64', 'data_common') + @($Maf | ForEach-Object { "data_maf$_" })

# ---- which parts are already installed (presence and size of every file in MANIFEST.sha256)
$manPath = Join-Path $Top 'MANIFEST.sha256'
if (-not (Test-Path -LiteralPath $manPath)) { Fail "$manPath not found" }
$rows = @{}
foreach ($line in [IO.File]::ReadAllLines($manPath)) {
    if (-not $line -or $line.StartsWith('#')) { continue }
    $a = $line -split '  ', 4
    if (-not $rows.ContainsKey($a[2])) { $rows[$a[2]] = New-Object System.Collections.ArrayList }
    [void]$rows[$a[2]].Add(@([int64]$a[1], $a[3]))
}
function Test-Part([string]$part) {
    foreach ($r in $rows[$part]) {
        $f = Join-Path $Top $r[1]
        $i = Get-Item -LiteralPath $f -ErrorAction SilentlyContinue
        if (-not $i -or $i.Length -ne $r[0]) { return $false }
    }
    return $true
}
$todo = @()
foreach ($p in $Parts) {
    if (-not $rows.ContainsKey($p)) { Fail "MANIFEST.sha256 has no part '$p'" }
    if (Test-Part $p) { Say "  $p`: already installed" } else { $todo += $p }
}
Say "DEPICT-GRCh38 v$Version in $Top"

if ($todo.Count) {
    $zipName = @{}
    foreach ($p in $todo) { $zipName[$p] = "depict_hg38_${p}_v$Version.zip" }
    New-Item -ItemType Directory -Force -Path $Dl | Out-Null

    # ---- where the zips come from: a local folder, or the Zenodo record
    $urls = @{}; $sizes = @{}
    if ($Source) {
        foreach ($n in @($zipName.Values) + 'SHA256SUMS.txt') {
            $f = Join-Path $Source $n
            if (-not (Test-Path -LiteralPath $f)) { Fail "$f not found" }
            $urls[$n] = $f; $sizes[$n] = (Get-Item -LiteralPath $f).Length
        }
        Say "Source: $Source"
    } else {
        if (-not $Record) {
            $rf = Join-Path $Top 'ZENODO_RECORD.txt'
            if (Test-Path -LiteralPath $rf) { $Record = (Get-Content -LiteralPath $rf | Where-Object { $_.Trim() -and -not $_.StartsWith('#') } |
                       Select-Object -First 1) }
            if ($Record) { $Record = $Record.Trim() }
        }
        if ($Record -match 'zenodo\.(\d+)$' -or $Record -match 'records?/(\d+)' -or $Record -match '^(\d+)$') {
            $Record = $Matches[1]
        } else {
            Fail ("no Zenodo record in ZENODO_RECORD.txt. Pass -Record <record number or DOI> (the DOI of the record " +
                  "for v$Version), or -Source <folder with the downloaded zips>")
        }
        [Net.ServicePointManager]::SecurityProtocol = [Net.ServicePointManager]::SecurityProtocol -bor [Net.SecurityProtocolType]::Tls12
        $api = "$ApiRoot/api/records/$Record"
        Say "Zenodo record $Record ($api)"
        try { $rec = Invoke-RestMethod -Uri $api -Headers @{ Accept = 'application/json' } }
        catch { Fail "could not read $api : $($_.Exception.Message)" }
        foreach ($f in $rec.files) {
            $u = $f.links.content; if (-not $u) { $u = $f.links.download }; if (-not $u) { $u = $f.links.self }
            $urls[$f.key] = $u; $sizes[$f.key] = [int64]$f.size
        }
        foreach ($n in @($zipName.Values) + 'SHA256SUMS.txt') {
            if (-not $urls.ContainsKey($n)) {
                Fail ("record $Record has no file $n. Is it the record of v${Version}? Files: " + (($urls.Keys | Sort-Object) -join ', '))
            }
        }
    }

    # ---- checksums of the zips
    $sumsFile = Join-Path $Dl 'SHA256SUMS.txt'
    if ($Source) { Copy-Item -LiteralPath $urls['SHA256SUMS.txt'] -Destination $sumsFile -Force }
    else { Invoke-WebRequest -Uri $urls['SHA256SUMS.txt'] -OutFile $sumsFile -UseBasicParsing }
    $sums = @{}
    foreach ($line in [IO.File]::ReadAllLines($sumsFile)) {
        $a = $line -split '\s+', 2
        if ($a.Count -eq 2) { $sums[$a[1].TrimStart('*')] = $a[0].ToLower() }
    }

    $total = ($todo | ForEach-Object { $sizes[$zipName[$_]] } | Measure-Object -Sum).Sum
    $free = (Get-PSDrive -Name (Split-Path -Qualifier $Top).TrimEnd(':') -ErrorAction SilentlyContinue).Free
    Say ("To install: {0} ({1:N1} GB of zips; about {2:N0} GB more once unpacked)" -f ($todo -join ', '), ($total / 1GB), ($total * 1.3 / 1GB))
    if ($free -and $free -lt $total * 2.4) {
        Fail ("not enough disk space: {0:N1} GB free, {1:N1} GB needed while unpacking" -f ($free / 1GB), ($total * 2.4 / 1GB))
    }

    $curl = (Get-Command curl.exe -ErrorAction SilentlyContinue).Source
    $tar = (Get-Command tar.exe -ErrorAction SilentlyContinue).Source
    foreach ($p in $todo) {
        $n = $zipName[$p]; $zip = Join-Path $Dl $n
        if (-not $sums.ContainsKey($n)) { Fail "SHA256SUMS.txt has no line for $n" }
        $have = (Test-Path -LiteralPath $zip) -and ((Get-Item -LiteralPath $zip).Length -eq $sizes[$n]) -and
                ((Get-FileHash -LiteralPath $zip -Algorithm SHA256).Hash.ToLower() -eq $sums[$n])
        if (-not $have) {
            Say ("{0}: getting {1} ({2:N2} GB)" -f $p, $n, ($sizes[$n] / 1GB))
            if ($Source) {
                Copy-Item -LiteralPath $urls[$n] -Destination $zip -Force
            } elseif ($curl) {
                & $curl -L --fail --retry 5 --retry-delay 10 -C - -o $zip $urls[$n]
                if ($LASTEXITCODE) {
                    # a finished or bad partial file makes curl -C fail; start over once
                    Remove-Item -LiteralPath $zip -Force -ErrorAction SilentlyContinue
                    & $curl -L --fail --retry 5 --retry-delay 10 -o $zip $urls[$n]
                    if ($LASTEXITCODE) { Fail "download of $n failed (curl exit $LASTEXITCODE); run the script again to resume" }
                }
            } else {
                Invoke-WebRequest -Uri $urls[$n] -OutFile $zip -UseBasicParsing
            }
            $h = (Get-FileHash -LiteralPath $zip -Algorithm SHA256).Hash.ToLower()
            if ($h -ne $sums[$n]) {
                Remove-Item -LiteralPath $zip -Force
                Fail "$n is damaged (SHA-256 $h, expected $($sums[$n])); deleted it, run the script again"
            }
        }
        Say "${p}: SHA-256 ok; unpacking"
        # every zip holds one top folder depict_hg38\ ; its contents go into this folder
        if ($tar) {
            & $tar -xf $zip -C $Top --strip-components 1
            if ($LASTEXITCODE) { Fail "unpacking $n failed (tar exit $LASTEXITCODE)" }
        } else {
            $tmp = Join-Path $Dl 'unpack'
            if (Test-Path -LiteralPath $tmp) { Remove-Item -LiteralPath $tmp -Recurse -Force }
            Expand-Archive -LiteralPath $zip -DestinationPath $tmp
            & robocopy (Join-Path $tmp 'depict_hg38') $Top /E /MOVE /NFL /NDL /NJH /NJS /NP | Out-Null
            if ($LASTEXITCODE -ge 8) { Fail "moving the files of $n failed (robocopy exit $LASTEXITCODE)" }
            Remove-Item -LiteralPath $tmp -Recurse -Force -ErrorAction SilentlyContinue
        }
        if (-not (Test-Part $p)) { Fail "$p is incomplete after unpacking $n" }
        if (-not $KeepZips) { Remove-Item -LiteralPath $zip -Force }
        Say "${p}: installed"
    }
    if (-not $KeepZips) { Remove-Item -LiteralPath $Dl -Recurse -Force -ErrorAction SilentlyContinue }
}

if ($NoSetup) { Say 'Done. Next: DEPICT_desktop\python\python.exe -E -s DEPICT_desktop\scripts\setup_install.py'; exit 0 }
$py = Join-Path $Top 'DEPICT_desktop\python\python.exe'
$setupArgs = @('-E', '-s', (Join-Path $Top 'DEPICT_desktop\scripts\setup_install.py'))
if ($SelfTest) { $setupArgs += '--selftest' }
Say "Running setup: $py $($setupArgs -join ' ')"
Push-Location $Top
try { & $py @setupArgs; $rc = $LASTEXITCODE } finally { Pop-Location }
exit $rc
