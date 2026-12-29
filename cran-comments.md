## Submission summary

bayesDP 1.3.10 fixes an incompatibility reported by Ioannis Kosmidis, the maintainer of detectseparation. Version 1.0 of detectseparation removes two arguments used by `bdplogit()` when checking for separation. The fix uses `classify = FALSE` with version 1.0 and retains the existing settings with earlier versions.

The package now requires registered symbols for calls to its compiled routines. This addresses the native routine registration notes for bayesDP 1.3.9 on the two Fedora R-devel checks. The corresponding check passed on Ubuntu R-devel.

## R CMD check results

All five GitHub Actions checks using `--as-cran --no-manual` completed with 0 errors, 0 warnings, and 0 notes.

* Ubuntu 26.04.1 LTS, R 4.6.2, R-devel (2026-12-27 r91164), and R 4.5.3
* Windows Server 2022 (x64), R 4.6.2
* macOS Tahoe 26.7.3 (arm64), R 4.6.2

I also checked the submission archive, built on Ubuntu with R 4.6.2, on macOS Tahoe 26.7.5 (arm64) with R 4.5.3.

* With detectseparation 0.5.0 from CRAN, `--as-cran --run-donttest` gave 0 errors, 0 warnings, and 1 note.
* With the development version of detectseparation 1.0 (commit `cb5330db`), `--run-donttest --no-manual` gave 0 errors, 0 warnings, and 0 notes.

The sole local note was “unable to verify current time”. The timestamp check passed in all five GitHub Actions environments. I also verified that no file in the submission archive had a timestamp later than the time reported by the CRAN server.

All 2,645 test assertions passed in each environment, with no warnings or skips. The examples, vignettes, PDF and HTML manuals, and documentation URL checks passed.

## Reverse dependencies

On 29 December 2026, no CRAN packages listed bayesDP in Depends, Imports, LinkingTo, Suggests, or Enhances.
