# Archive

Files moved here during workspace cleanup.
Step-05 cleanup: 2026-05-30.
Step-06 cleanup: 2026-06-04.
All files are preserved exactly as found — nothing was deleted.
To restore any file, move it back to its mirrored location under the project root.

## What supersedes what

### Scripts/SEMs_data_all_final.R
Supersedes:
- `Scripts/08_reemit_selection_csvs.R` — one-off CSV format fix for data_all model_selection files
- `Scripts/08b_fix_remaining_csvs.R` — second-pass fix for CSVs missed by 08
- `Scripts/08c_verify_csvs.R` — post-fix schema verification (superseded by verify_consolidation.R)
- `Scripts/14_rawrich_families_all.R` — raw_rich family diagnostics; decisions recorded in SEMs_data_all_final.R §B
- `Scripts/15b_bees_all_rr.R` — bees-only data_all raw_rich rerun; superseded by 15bc which re-ran bees+sdlngs together
- `Scripts/15bc_bees_sdlngs_all_rr.R` — bees+sdlngs data_all raw_rich rerun (conexão inválida in 15_SEMs_all_rr.R); models on disk, folded into §B

### Scripts/SEMs_pasture_final.R
Supersedes:
- `Scripts/09_pasture_families.R` — pasture abundance family diagnostics; decisions recorded in SEMs_pasture_final.R §A
- `Scripts/10b_sdlngs_pasture_rerun.R` — sdlngs pasture Stage 2 rerun (conexão inválida in 10_SEMs_pasture.R); models on disk, folded into §A
- `Scripts/15e_bees_pasture_rr.R` — bees pasture raw_rich rerun (conexão inválida in 16_SEMs_pasture_rr.R); models on disk, folded into §B

### Scripts/SEMs_cacao_final.R
Supersedes:
- `Scripts/12_cacao_families.R` — cacao abundance family diagnostics; decisions recorded in SEMs_cacao_final.R §A
- `Scripts/13a_bact_cacao_rerun.R` — bact cacao full rerun (conexão inválida in 11_SEMs_cacao.R); models on disk, folded into §A. Note: script header says "winner=M1" (earlier estimate); CSV on disk and SEMs_cacao_final.R correctly record winner=M2.
- `Scripts/13b_noc_insc_cacao.R` — two failed noc_insc cacao attempts (Windows AppControl blocked Stan DLL); exclusion documented in SEMs_cacao_final.R §A comment
- `Scripts/17b_SEMs_cacao_rr.R` — cacao raw_rich targeted rerun (17_SEMs_cacao_rr.R crashed at noc_insc during sampling); all priors hardcoded, models on disk, folded into §B

### Scripts/verify_consolidation.R
Supersedes:
- `Scripts/08c_verify_csvs.R` — earlier schema-only CSV check (now part of full prior/family verification)

### Orchestration (run complete, not superseded by a specific script)
- `Scripts/run_overnight_rr.ps1` — PowerShell script that orchestrated the overnight raw_rich pipeline runs (15bc → 16 → 17); all runs complete
- `Output/overnight_rr_master.log` — log from run_overnight_rr.ps1

## Log and err files

Each log/err file is the output of the script with the matching name:

| Archived file | Source script |
|---|---|
| `Output/10b_sdlngs_rerun.log` | Scripts/10b_sdlngs_pasture_rerun.R |
| `Output/13a_bact_rerun.log` | Scripts/13a_bact_cacao_rerun.R |
| `Output/13a_bact_rerun.err` | Scripts/13a_bact_cacao_rerun.R |
| `Output/15bc_reruns_rr.log` | Scripts/15bc_bees_sdlngs_all_rr.R |
| `Output/15bc_reruns_rr.err` | Scripts/15bc_bees_sdlngs_all_rr.R |
| `Output/15e_bees_pasture_rr.log` | Scripts/15e_bees_pasture_rr.R |
| `Output/15e_bees_pasture_rr.err` | Scripts/15e_bees_pasture_rr.R |
| `Output/17b_cacao_rr.log` | Scripts/17b_SEMs_cacao_rr.R |
| `Output/17b_cacao_rr.err` | Scripts/17b_SEMs_cacao_rr.R |
| `Output/overnight_rr_master.log` | Scripts/run_overnight_rr.ps1 |
| `Output/verify_continued.log` | Intermediate verification runs during consolidation |
| `Output/verify_continued.err` | Same |
| `Output/verify_consolidation.log` | Scripts/verify_consolidation.R (run during consolidation) |
| `Output/verify_consolidation.err` | Same |

---

## Step-06 archive (2026-06-04)

### Scripts/06_SEMs_rec_combined_final.R
Supersedes:
- `Scripts/06_SEMs_rec_combined.R` — original fitting script; fitting logic folded into §0–B of the consolidated record

### Scripts/06_SEMs_rec_pasture_final.R
Supersedes:
- `Scripts/06_SEMs_rec_pasture.R` — original fitting script; folded into consolidated record

### Scripts/06_SEMs_rec_cacao_final.R
Supersedes:
- `Scripts/06_SEMs_rec_cacao.R` — original fitting script; folded into consolidated record

### Scripts/06_SEMs_og_final.R
Supersedes:
- `Scripts/06_SEMs_og_only.R` — original fitting script; Section B models on disk; folded into §B of consolidated record
- `Scripts/06_SEMs_og_sectionA_rerun.R` — Section A rerun after resp-tag bug fix ("rr_rich_mn"→"rrrichmn"); bug and fix documented in 06_SEMs_og_final.R header §A technical note; all Section A models on disk are from this rerun

### One-off diagnostic and setup scripts (step 06)
- `Scripts/06_diag_temp.R` — multi-dataset V/M diagnostic; phi values incorporated into fitting scripts
- `Scripts/06_diag_og.R` — OG-specific phi diagnostic; results incorporated into 06_SEMs_og_final.R §A1/B2
- `Scripts/06_smoke_test.R` — one-time renv/package verification at session start; passed; no ongoing use

### Step-06 run logs (Output/model_selection_06/)

| Archived file | Source run |
|---|---|
| `Output/model_selection_06/rec_combined_fit.log` | 06_SEMs_rec_combined.R (rec_combined fitting run) |
| `Output/model_selection_06/rec_combined_fit.err` | Same |
| `Output/model_selection_06/rec_combined_fit.log.err` | Artefact from earlier aborted run attempt |
| `Output/model_selection_06/rec_pasture_fit.log` | 06_SEMs_rec_pasture.R |
| `Output/model_selection_06/rec_pasture_fit.err` | Same |
| `Output/model_selection_06/rec_cacao_fit.log` | 06_SEMs_rec_cacao.R |
| `Output/model_selection_06/rec_cacao_fit.err` | Same |
| `Output/model_selection_06/og_only_fit.log` | 06_SEMs_og_only.R (Section B succeeded; Section A failed due to resp-tag bug) |
| `Output/model_selection_06/og_only_fit.err` | Same |
| `Output/model_selection_06/og_sectionA_rerun.log` | 06_SEMs_og_sectionA_rerun.R (bug fix rerun) |
| `Output/model_selection_06/og_sectionA_rerun.err` | Same |

---

## Intermediate diagnostic scripts (Output/)

These were temporary R scripts written during consolidation to extract/check
prior values from saved models. The values they produced are now hard-coded
and annotated in the three _final.R scripts.

| Archived file | Purpose |
|---|---|
| `Output/ptmp.R` | Temporary prior table inspection |
| `Output/ptmp2.R` | ants_p prior table check |
| `Output/extract_priors_tmp.R` | Early prior extraction, data_all |
| `Output/extract_priors_pasture.R` | Pasture abundance shape prior extraction |
| `Output/check_prior_table_tmp.R` | Prior checking scratch script |
| `Output/extract_priors_cacao.R` | Cacao abundance shape prior extraction |
| `Output/check_cacao_resp.R` | Checked CMeanIndex1/CDeltaIndex1 resp tags in cacao models |
