# Environment helper for Keysight ADS 2027 headless automation (Windows PowerShell 5.1)
$env:HPEESOF_DIR = "G:\Program Files\Keysight\ADS2027"
$adsBin = "$env:HPEESOF_DIR\bin"
$momBin = "$env:HPEESOF_DIR\Momentum\2027.00\win32_64\bin"
$adsPyDir = "$env:HPEESOF_DIR\tools\python"
$script:AdsPython = "$adsPyDir\python.exe"
$script:AdsEmproEnvBat = "$adsBin\adsEmproEnv.bat"

if ($env:PATH -notlike "*$adsBin*") {
    $env:PATH = "$adsBin;$momBin;$adsPyDir;$env:PATH"
}

function Invoke-AdsPython {
    param(
        [Parameter(Mandatory = $true)][string]$ScriptPath,
        [string[]]$ScriptArgs = @()
    )
    & $script:AdsPython $ScriptPath @ScriptArgs
    if ($LASTEXITCODE -ne 0) {
        throw "ADS Python failed ($LASTEXITCODE): $ScriptPath"
    }
}

function Invoke-EmproPython {
    param(
        [Parameter(Mandatory = $true)][string]$ScriptPath,
        [string[]]$ScriptArgs = @()
    )
    # Note: Always pass a .py file path (never inline -c with parentheses)
    # because adsEmproEnv.bat executes 'call %args%'.
    $env:HPEESOF_DIR = "G:\Program Files\Keysight\ADS2027"
    & $script:AdsEmproEnvBat --silent python $ScriptPath @ScriptArgs
    if ($LASTEXITCODE -ne 0) {
        throw "EMPro/RFPro Python failed ($LASTEXITCODE): $ScriptPath"
    }
}
