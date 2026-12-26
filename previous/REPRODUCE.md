# Reproducing the certificates offline

Use a writable copy of this directory as the working directory. You need a 64-bit Python 3.10 or newer with the standard library, and a C++17 GCC toolchain with signed `__int128` and `-ftrapv`. Enable Python assertions. Do not use `-O` or set `PYTHONOPTIMIZE`. Keep ordinary floating-point semantics. No downloads, external datasets, solver, multiprecision library or GPU are required once the tools are installed.

Tested with CPython 3.13.7 and GCC 16.2.0 on 64-bit Windows. The data file is about 16.1 MiB. Allow a few GiB of free RAM, a writable temporary directory for the compiler and time for two substantial single-process checks. The following measurements are indicative wall times and approximate peak process working sets for an AMD Ryzen 7 9800X3D. They exclude compilation and depend on system load.

| Check | Observed resources | Expected evidence |
|---|---|---|
| Constant and seam tests | Under one second | [small.log](logs/small.log) records four remainder bounds and 216 joins |
| Two nine-site graphs | Under one second | [nine.log](logs/nine.log) gives 217 paths each, 24,489 compatible pairs |
| Full lower family | 165 s, about 889 MiB | [lower.log](logs/lower.log) gives 5,763 tables, 51,453 keys and the strict dyadic check |
| Full continuous upper bound | 619 s, about 5.6 MiB | [upper.log](logs/upper.log) gives 1,288 initial checks and 2,579,097 leaves |

## 1. Check file integrity

[SHA256SUMS](SHA256SUMS) covers every distributed file except itself. Preserve the distributed bytes including line endings. In a POSIX shell with GNU coreutils run `sha256sum -c SHA256SUMS`. In PowerShell use

~~~powershell
Get-Content -LiteralPath SHA256SUMS | ForEach-Object {
    $expected, $file = $_ -split '  ', 2
    if ((Get-FileHash -Algorithm SHA256 -LiteralPath $file).Hash -ne $expected) {
        throw "Checksum mismatch for $file"
    }
}
~~~

This detects changed files relative to this manifest. It cannot establish the mathematical assertions.

## 2. Run the checks

In PowerShell, from the package root, run the following commands. Each Python command prints its results to the terminal. The executable is a local build product.

~~~powershell
python -B small.py
if ($LASTEXITCODE) { throw 'constant checks failed' }
python -B nine.py
if ($LASTEXITCODE) { throw 'nine-site checks failed' }
python -B proof.py polished.json
if ($LASTEXITCODE) { throw 'lower check failed' }
g++ -std=c++17 -O3 -Wall -ftrapv gate.cpp -o recheck.exe
if ($LASTEXITCODE) { throw 'compilation failed' }
.\recheck.exe knotcoeff.txt 2116
if ($LASTEXITCODE) { throw 'upper check failed' }
~~~

For a POSIX shell with a compatible compiler use

~~~sh
set -e
python3 -B small.py
python3 -B nine.py
python3 -B proof.py polished.json
g++ -std=c++17 -O3 -Wall -ftrapv gate.cpp -o recheck
./recheck knotcoeff.txt 2116
~~~

The checks were run on Windows with the flags above. The POSIX spelling is provided for portability. Use the supplied filenames and target **exactly**. The frozen C++ source has legacy defaults and a strip-selection mode. Omitting `2116` changes the target. Extra range arguments can skip most or all of the cover. A `PART` result is insufficient.

## 3. Interpret a run

Require successful exit and a final `PASS` for each check. A crash, disabled assertion, failed compilation or unresolved box supplies no certificate. The four reference logs are fresh outputs of the packaged checks in isolated working directories, with line endings and trailing whitespace normalized. They contain no elapsed-time or host records.

* [small.py](small.py) checks the fixed-point constants and [table](knotcoeff.txt) layout. It cannot replace the full search.
* [nine.py](nine.py) uses exact bisector tests and bounded square roots to compare all path pairs. Its optima apply only to the two queries in [the example](FINITE.md).
* [proof.py](proof.py) rebuilds the triangulations from [polished.json](polished.json). Look for root `139729109534142017118895639`, instance 1775, 25 hops and minimum slack `11950722121028067` over 450 alternatives. The final `strict bounds per 10^38` line uses the explicit 25 radicands and denominator. Earlier printed intervals use coarser rounding.
* [gate.cpp](gate.cpp) must cover strips 0 through 9 and finish with `PASS 2.116` followed by counts and a depth histogram. The displayed decimal is rounded. The certified rational is the lower fixed-point endpoint explained in [Continuous estimates](INTERVALS.md). Floating-point trial choices can affect subdivision statistics across platforms. Investigate discrepancies separately from whether a complete cover passed.

The reconstruction programs do not read the reference logs. For the mathematical deductions from their tests, read the [main proof](PROOF.md) and its appendices.

