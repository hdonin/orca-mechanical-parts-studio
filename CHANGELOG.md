# Changelog — Orca Mechanical Parts Studio

## v1.2.0 (2026-12-13)
- **4 New Watertight Mechanical Studios (9 → 13 Studios, `0 open edges`):**
  - **Print-in-Place Planetary Gear Set (`Planetary`):** Sun gear + 3/4/5 planets + internal toothed ring gear (`Z_ring = Z_sun + 2×Z_planet`), configurable module & PIP clearance, and live gear ratio readout.
  - **GT2 / HTD Timing Pulleys (`GT2 Pulley`):** GT2 (2 mm), HTD-3M, and HTD-5M belt profiles (`12–64` teeth), dual belt retention flanges, optional hub, and D-Shaft (NEMA17) / Round / Hex bores.
  - **Rack & Pinion (`Rack/Pinion`):** Linear toothed rack with base mounting holes + optional matching pinion gear placed on the plate.
  - **Print-in-Place Roller Bearing (`Bearing`):** Default 608 (`22×8×7 mm`) or fully parametric inner/outer V-grooved races with captive double-cone rollers (zero supports required).
- **Ultrawide & HiDPI Responsive UI + OrcaSlicer 2.5 Pages Compatibility:** Centered `max-width: 1120px` `.app-shell`, `auto-fit` tab grid, `devicePixelRatio` + `ResizeObserver` `syncPreviewCanvas()` for crisp 21:9 rendering, full 7-language tab translations, `numpy` + `rectpack` stack, trimmed Short Description (`278/350` chars), and exposed both `get_ui()` + `get_html()`.

## v1.1.0
- Added **Studio 7: Spur Gears & Meshed Gear Pairs** (module `1.0–4.0 mm`, `8–60` teeth, Round / D-Shaft / Hex bore, auto-spaced meshed gear pair with `0.35 mm` FDM backlash).
- Added **Studio 8: Knurled Thumbscrew Knobs** with exact M3, M4, M5, M6, and M8 captive hex nut/bolt pockets.
- Added **Studio 9: Parametric Pipe & Cable Clamps** (1-ear or 2-ear mounting tabs with custom screw holes).
- Added full SevenLabs 3D ecosystem cross-links and automated CI pre-publish guards (`< 990 KB` Low-risk guard + Node.js JS syntax check).

## v1.0.0
- Initial release with 6 offline studios (Springs, Hose/Funnel Adapters, Washers/Spacers, Cable Strain Relief/P-Clips, L-Brackets, Print-in-Place Hinges).
