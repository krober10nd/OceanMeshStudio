# Change: Run with the packages that come with Debian and Ubuntu

Status: agreed 2026-12-31; built on `run-on-debian-packages`, from `main`.

## Why
- The README gives only pip commands. Recent Debian and Ubuntu releases refuse to let pip install into the system's Python.
- pip is not needed: the software runs from a plain copy of the source with Python, numpy and scipy.
- scipy 1.12 or newer was asked for, but Debian 12 comes with 1.10 and Ubuntu 24.04 with 1.11. The one cause found is the name of the tolerance in scipy's conjugate gradients (`tol` before 1.12, `rtol` since), used by the direct smoother above 300,000 unknowns.

## What changes
**A. Older scipy**: the direct smoother uses either name. The tests also run on Debian 12 and Ubuntu 24.04 with apt's Python, numpy and scipy, without pip. They pass, so scipy 1.10 or newer is asked for instead of 1.12.
   One test counted the elements that span a channel by themselves; on Debian 12 matching the channel split one of them at the shore (as it does on any scipy with 11 iterations instead of 12). It now checks that there is no new narrow place.
**B. Instructions**: the README and the guide give the apt commands for Debian and Ubuntu first; pip stays for Windows and macOS.

## Not in this change
- A Debian package, which could go under `packaging/debian/`.
- Building a `.deb` for each release, once there is one.

## Impact
- Specs: new `installation`.
- Code: `operators.py` (`_cg`), `pyproject.toml`, `.github/workflows/tests.yml`, `tests/test_headless.py`.
- No new dependency; meshes do not change.
