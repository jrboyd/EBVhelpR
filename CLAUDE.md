# EBVhelpR

R package that loads and harmonizes the EBV DLBCL project data: WGS (bigwig
pileups), Phenocycler, RNAscope (4plex, 3plex+IF) and CosMx. It resolves
per-assay source files, harmonizes sample IDs (`D-EB-12` / `D_EB_12`,
probe controls, rescans) and joins EBER status. Done means the analysis
projects get a consistent table from one call.

Consumers: `paper1_enhanced_EBV_detection` (figures; the presentation scripts
moved there 2026-05-11), `P1_phenocycler_and_rnascope`, `P2_viral_WGS` (reads
`eber_status.xlsx` / `survival_040626.xlsx` from this clone via
`EBVHELPR_EXTDATA`).

## Where things live

- **Code:** only `~/repos/packages/EBVhelpR` (Windows: `~/repos/packages/EBVhelpR`
  too). Build and install from here; there is no other clone.
- **The old VACC folder `/gpfs1/pi/avolaric/files_jrboyd/EBVhelpR`** was a
  checkout that also held outputs. Since 2026-12-16 it holds only those outputs
  (`output_presentation_04092026_v{1,6}/`, `presentation_cache/`,
  `validated_cells/`, `tmp.png`). Its `.git`, plus its last uncommitted edits
  (April 2026, not merged, judged superseded), are in
  `~/repos_vacc_git_backup_20261216/EBVhelpR.*`. No code reads that folder.
- **Data roots**, all overridable by environment variable, otherwise found
  through the registry in `inst/extdata/data_locations.csv` and
  `data_sources.csv` (`ebv_location_root()`, `ebv_path()`), then legacy
  hardcoded paths:
  - `EBVHELPER_DATA_DIR`: collaborator HALO exports
    (VACC `/gpfs1/home/j/r/jrboyd/VolaricDataAndScriptsForJoe/`).
  - `EBVHELPER_IMAGE_DIR`: OME-TIFF image tree (VACC
    `/netfiles/volaric_research/DLBCL_EBV_detection/image_files/`; Windows the
    `Z:` FUSION drive, or `G:/project_data/EBV_image_files` on home).
  - `EBVHELPER_WGS_DIR`: P2's bigwigs (set by `~/.config/repos-env.sh` on
    VACC, the user env on Windows).
  - `EBVHELPER_STATUS_FILE`: overrides the packaged `eber_status.xlsx`.
  - `EBVHELPER_MIRROR_DIR`, `EBVHELPER_CLEANUP_LOG`: data mirror tooling.
- Per-cell stores by assay (VACC): `/gpfs1/home/j/r/jrboyd/EBVhelpR_data/`.

## Traps

- **`load_meta_data()` reads the installed package's copy** of
  `inst/extdata/eber_status.xlsx` (via `system.file()`). Editing the sheet
  changes nothing until the package is reinstalled.
- Datasets marked ON HOLD in `data_sources.csv` (the 2024 tumor-region sets)
  make `ebv_path()` warn; that is intended.
- `D_EB_2` has two RNAScope Round 1 images (`D-EB-2.ome.tiff` and
  `2468_D-EB-2_Rescanned_Cropped.ome.tiff`); only `2468_D-EB-3` is dropped as
  a known bad image in `get_tiff_file_path_df()`. Code that expects one image
  per sample and assay will fail on D_EB_2. Not yet investigated.
- `validated_cells/*.png` and `tmp.png` are tracked although `*png` is in
  `.gitignore` (added before the ignore rule).
- Root-level `dev_*.R`, `view_probe_signal.R`, `validate_cell_alignments.R`,
  `tiff_*.R`: exploratory scripts, not package code (`.Rbuildignore`).
- `ISSUES.md` is the QC log from 2026-09; check an item's status there before
  "fixing" it.

## Install (VACC)

```bash
R_LIBS_USER=~/R/x86_64-pc-linux-gnu-library/4.5 \
  /gpfs1/sw/rh9/pkgs/stacks/gcc/13.3.0/R/4.5.1/bin/R CMD INSTALL ~/repos/packages/EBVhelpR
```

Installed on VACC: 0.1.11 (2026-12-15). Depends on `TiffPlotR`
(`~/repos/packages/TiffPlotR`).
