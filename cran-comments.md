## Submission

This is a new submission.

## Test environments

* local: Ubuntu 26.04.1 LTS, R 4.6.1
* GitHub Actions:
  * macOS (arm64), R 4.6.2
  * Windows, R 4.6.2
  * Ubuntu, R-devel (2026-12-14 r91092), R 4.6.2 and R 4.5.3

## R CMD check results

Local: 0 errors | 0 warnings | 3 notes

GitHub Actions: 0 errors | 0 warnings | 0 notes on every platform

Notes from the local check:

* New submission.

* Compilation used the following non-portable flag(s):
  '-mno-omit-leaf-frame-pointer'

  This flag comes from the local Ubuntu build of R, not from the package.

* Skipping checking HTML validation: no command 'tidy' found.

  HTML Tidy is not installed on the local machine.
