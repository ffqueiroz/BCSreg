## Test environments

* local: Windows 11 x64, R 4.6.1
* win-builder: R Under development (unstable) (2026-12-12 r91071 ucrt)

## R CMD check results

0 errors | 0 warnings | 0 notes

## Reverse dependencies

There are currently no reverse dependencies.

## Comments

This is an update of an existing CRAN package (1.1.1 -> 1.2.0). It fixes
several bugs (see NEWS.md). `influence()` is now registered as an S3 method
for `stats::influence()`, so the package no longer masks the generic from stats.
