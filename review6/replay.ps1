param([ValidateSet('hash','competitive','upper','lower','all')][string]$Phase='hash')
$ErrorActionPreference='Stop'
$root=$PSScriptRoot
$dest=Join-Path $root 'replay'
function Confirm-Run([string]$label) {
    if($LASTEXITCODE -ne 0){throw "$label failed ($LASTEXITCODE)"}
}
foreach($s in (Get-Content -LiteralPath (Join-Path $root 'SHA256SUMS.txt'))){
    if($s -notmatch '^([0-9a-fA-F]{64})  ([^/\\]+)$'){throw "Bad manifest line $s"}
    $want=$Matches[1]
    $name=$Matches[2]
    if((Get-FileHash -LiteralPath (Join-Path $root $name) -Algorithm SHA256).Hash -ne $want){throw "Bad SHA256 $name"}
}
Write-Output 'PASS hashes only'
if($Phase -eq 'hash'){return}
New-Item -ItemType Directory -Force -Path $dest | Out-Null
$old=@($env:TEMP,$env:TMP,$env:OMP_NUM_THREADS,$env:PYTHONUTF8)
Push-Location -LiteralPath $dest
try {
    $env:TEMP=$dest
    $env:TMP=$dest
    $env:OMP_NUM_THREADS='4'
    $env:PYTHONUTF8='1'
    if($Phase -in 'competitive','all'){
        python -B ../competitive.py ../competition.bin 11
        Confirm-Run 'competition'
    }
    if($Phase -in 'upper','all'){
        Copy-Item -LiteralPath ../gen.py,../table.dat -Destination . -Force
        python -B gen.py
        Confirm-Run 'grid'
        if((Get-FileHash -LiteralPath ./grid.dat).Hash -ne (Get-FileHash -LiteralPath ../grid.dat).Hash){throw 'Grid mismatch'}
        g++ -std=c++20 -O3 -march=native -Wall -fopenmp ../final.cpp -o upper.exe
        Confirm-Run 'build upper'
        ./upper.exe 590815976115666
        Confirm-Run 'verify upper'
    }
    if($Phase -in 'lower','all'){
        g++ -std=c++20 -O3 -march=native -Wall -fopenmp -ftrapv ../attain.cpp -lgmp -o lower.exe
        Confirm-Run 'build lower'
        ./lower.exe ../family.bin
        Confirm-Run 'verify lower'
        $text=(Get-Content -Raw -Encoding utf8 -LiteralPath ../radicals.py).Replace("Path('family.bin')","Path('../family.bin')")
        [System.IO.File]::WriteAllText((Join-Path $dest 'witness.py'),$text,[System.Text.UTF8Encoding]::new($false))
        python -B witness.py
        Confirm-Run 'witness'
    }
} finally {
    $env:TEMP,$env:TMP,$env:OMP_NUM_THREADS,$env:PYTHONUTF8=$old
    Pop-Location
}
