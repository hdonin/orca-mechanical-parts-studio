# Changelog

## [1.3.1] - 2026-12-25
### Fixed
- **Windows 11 / OrcaSlicer 2.5.4 Activation Reliability**: Removed the legacy `rectpack` dependency (sdist-only on PyPI with no prebuilt wheels, which could fail `uv` installation during plugin activation on Windows 11). The plugin now depends solely on `numpy` with prebuilt wheels on all platforms.

## v1.3.0 (2026-12-22)
- Fixed concentric & multi-part `.3MF` assembly alignment so PIP Planetary Gears, PIP 608 Roller Bearings, Spur Gear Pairs, and Rack & Pinion assemblies keep exact relative coordinates on the build plate.
- Eliminated non-manifold edges in Print-in-Place Hinges and Reinforced L-Brackets (0 open edges, 0 non-manifold edges across all 17 test configurations).
- Grounded PIP Bearing rollers at `Z = 0` with bottom/top chamfers for reliable first-layer bed adhesion.
- Added UX 2.0 1-Click Quick Start Recipes bar and fixed Adaptive Light/Dark theme contrast and toggle behavior.
- Standardized `.github/workflows/publish-orca-cloud.yml` OIDC publishing workflow.
