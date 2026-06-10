README — Nglycans_analysis_classification_MERGED_v2.R

Purpose
-------
This script is the merged, complete N-glycan analysis pipeline. It combines the original MS1 processing/classification workflow with the updated MS2 fragment-check workflow and the final sample-specific ratio-remake workflow.

The script should replace the older combined file named:
  Nglycans_analysis_classification.R

Main input files expected in the working directory
-------------------------------------------------
1. Matrigel and Fetuin (Skyline Report).csv
   - Skyline MS1 report used for ordering, intensity extraction, RT/IDOTP QC, and initial composition-based classification.

2. Match MS1 and MS2.csv
   - Mapping file used to build the Skyline small-molecule MS2-only transition list.

3. MS2 report.csv
   - Skyline MS2 report used to check diagnostic fragments and support/refine N-glycan classification.

Main output folder
------------------
N_Glycan_Output/

Main output files
-----------------
1. N_Glycan_Ordered_RT_IDOTP_bySampleType.xlsx
   - Ordered MS1 QC workbook.
   - Contains RT/IDOTP information, ordered glycans, and per-sample information.

2. N_Glycan_Classifications_and_Ratios.xlsx
   - Initial MS1/composition-based classification and ratio workbook.

3. MS2_Transition_List/Skyline_SMALL_MOLECULE_MS2_ONLY_TL_with_Molecules2_RT_isomers_plus_H3N4_2AB.tsv
   - MS2-only Skyline transition list.

4. MS2_Transition_List/Molecules2_RT_isomer_targets_used.tsv
   - RT/isomer target table used to build the MS2 transition list.

5. MS2_Transition_List/Skyline_SMALL_MOLECULE_MS2_ONLY_report.tsv
   - Template/report description for Skyline export.

6. N_Glycan_MS2_Classification_Check_v33_lewis_size_sialyl_parent_fixed.xlsx
   - Updated MS2 classification check workbook.
   - Includes final MS2-supported classifications, deleted invalid glycans, alpha-gal indicators, motif calls, and Rule_Reference.

7. N_Glycan_Classifications_and_Ratios_MS2_checked_sample_specific.xlsx
   - Final validated workbook.
   - Ratios are recalculated after removing invalid glycans and applying MS2-supported sample-specific classifications.
   - Ratio values are decimals between 0 and 1, not percentages.

Pipeline stages
---------------
Stage 1 — MS1 N-glycan processing, composition-based classification and ratios
- Reads the main Skyline MS1 report.
- Extracts glycan composition and counts H, N, F, Am, E, and S.
- Produces ordered RT/IDOTP QC tables.
- Generates initial intensities and ratios.
- Produces the first classification workbook.

Stage 2 — Build Skyline small-molecule MS2 transition list
- Uses Match MS1 and MS2.csv and the ordered MS1 workbook.
- Builds an MS2-only transition list for diagnostic-fragment checking.
- Keeps glycan/isomer-specific RT targets.

Stage 3 — Diagnostic-fragment-supported MS2 classification check
- Uses MS2 report.csv and the ordered MS1 workbook.
- Fragment names are matched exactly as they appear in the input.
- Fragments are matched by exact glycan/isomer name.
- Composition-level fragment sharing is not used.
- A fragment is considered detected when the MS2 report Area is non-zero in at least one row.

Stage 4 — Final sample-specific ratio remake
- Reads the original ratio workbook from Stage 1 and the MS2 check workbook from Stage 3.
- Removes glycans listed in Deleted_Invalid_Glycans.
- Replaces N-glycan class calls with MS2-supported classifications.
- Uses sample-specific classifications for class ratios: Control/Fetuin/Matrigel sheets are used according to the matching sample group.
- Keeps the original class only as QC metadata.
- Recalculates structure-level ratios and class-level ratios from checked intensities.
- Adds motif-ratio sheets for core fucosylation, Lewis-like antenna fucosylation, sialylated Lewis-like antenna, and potential alpha-galactosylation.
- Removes old Glycan_Mean_SD_By_Group and Class_Mean_SD_By_Group sheets.

Updated classification rules implemented in Stage 3
---------------------------------------------------
Base N-glycan class
- N = 2 and H = 1-10 is treated as high-mannose / oligomannose-like.
- Paucimannose is merged into the high-mannose / oligomannose-like category in the MS2 check.
- N > 2 is never classified as high-mannose by the MS2-supported logic.

Hybrid-like vs complex-like
- For N > 2 glycans, H4N2-2AB is the decisive diagnostic fragment supporting hybrid-like classification, unless the glycan is already handled as high-mannose / oligomannose-like.
- H4N3-2AB is not decisive.
- H3N4-2AB supports complex-like only if H1N3-2AB is absent.
- H2N3-2AB or H3N3-2AB together with H4N2/H5N2/H6N2 is not sufficient to call hybrid-like without H4N2-2AB.
- Composition alone is no longer used to call hybrid-like. The previous Hex/HexNAc minimum is kept only as context.

Potential alpha-galactosylation
- Only unlabelled H2 and H3N1 are used as alpha-gal indicators.
- H2-2AB, H2N1, H2N1-2AB, and H3N1-2AB are not used as alpha-gal evidence.
- Complex-like glycans with N >= H + 2 are retained and flagged for unusual Hex/HexNAc balance/manual review rather than being deleted.

Deleted invalid glycans
- N = 2, H1-10 glycans containing Am/E/S are deleted from scored output.
- H = 3 and N > 4 glycans are deleted from scored output.

Fucosylation motif calls
- Core fucosylation: called when N1F1-2AB is detected and the parent glycan contains F.
- Lewis-like antenna fucosylation: called only when the parent glycan contains F and passes the size gate.
- Lewis-like is not called when the parent has exactly one F and N1F1-2AB/core fucose is detected.
- H1N1F1 is strong direct support.
- H2N3F1-2AB is reported as additional support but is not required.

Sialylated Lewis-like antenna
- Called when Lewis-like antenna fucosylation is present and the parent contains Am and/or E.
- Also called when H1N1Am1F1 and/or H1N1E1F1 is detected.

Final ratio rules
-----------------
- All ratio sheets are recalculated from checked intensities.
- Ratios are decimals from 0 to 1, not percentages.
- Class ratios use sample-specific MS2-supported classifications, not a single consensus class.
- Consensus and by-group classification sheets are retained for QC and manual checking.

Important notes
---------------
- Keep matrigel written in lowercase in manuscript-facing text, but do not rename required input files unless the script configuration is updated accordingly.
- If you only want to run selected parts of the pipeline, change these flags at the top of the R script:
  run_stage_1_ms1_classification
  run_stage_2_transition_list
  run_stage_3_ms2_classification
  run_stage_4_final_validation

Suggested run order
-------------------
1. Run Stage 1 to create the ordered MS1 workbook and initial ratio workbook.
2. Run Stage 2 to generate the MS2-only Skyline transition list.
3. Export the MS2 report from Skyline as MS2 report.csv.
4. Run Stage 3 to generate the MS2 classification check workbook.
5. Run Stage 4 to generate the final MS2-checked sample-specific ratio workbook.
