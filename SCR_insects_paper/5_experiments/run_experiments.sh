#!/usr/bin/env bash
# =============================================================================
# Step 5 - wet-lab experiments: reporter screen, dual-luciferase assays, proteomics amino-acid substitutions
# (Figure 3 panels D-J; Supplementary Figures S35, S36, S38-S45, S47, S49, S51).
#
# Usage (from the folder SCR_insects_paper/):  bash 5_experiments/run_experiments.sh
# Needs   the static inputs in 1_input_data/metadata/ (screen counts, luciferase readings, T7 record) and, for the tier marks in panel I only,
#         the catalogue of step 3 (results/3_readthrough_prediction/catalogue/scored_candidates_T3.tsv).
# Time    ~3 min, < 1 GB RAM.  Results: results/5_experiments/ (nothing is overwritten: stops if the folder exists)
#   data/      the screen (T9: recomputed from raw counts), hits (T7) and luciferase (T12) tables
#   stats/     screen statistics (negative-binomial model, as run for the paper), panel data, tests, CARYY motif counts
#   figure3/   panels D-J (PDF + PNG), the assembled page Figure3_DJ_<label>.pdf/.png (data check) and
#              Figure3.pdf/.png = the authors' final page, tier digits checked against this catalogue (the paper's Figure 3)
#   supplementary/{luciferase,screen,proteomics,rnafold}/   numbers behind the supplementary figures
#   supplementary_figures/   S35, S36, S38-S45, S47, S49, S51 as PDF + PNG
#
# Scripts
#   1_build_screen_inputs.R       T9 CPM/logFC from raw counts; T7, T12 from the static files
#   2b_assemble_screen_tables.R   T9 with the recomputed statistics; check of the T7 hits
#   2_screen_statistics.R         screen: readthrough per element, medium vs low sorting bins, both replicates (T9 stats)
#   3_screen_panel_data.R         numbers behind panels D-G
#   4_caryy_motif.R               CARYY motif after the stop codon: active vs inactive screen genes
#   5_luciferase_statistics.R     numbers and tests behind panels H-J
#   6_figure3_panels.R            draws panels D-J from the saved numbers (no statistics recomputed)
#   6b_figure3_published_page.R   Figure 3 as published (authors' page, panels A-K) with the panel-I tier digits of this
#                                 catalogue (changed digits redrawn; dagger = gene without a tier); needs gs + pdftk
#   7, 8   luciferase supplementary figures S38, S39, S42, S44, S45, S49 (numbers, then drawing)
#          (S49B is tested as Fig. 6A and reads its wells, so the boosting figure, scripts 14-16, runs first)
#   9, 10  screen supplementary figures S35, S36, S40, S41
#   11, 12 proteomics: amino acids found at the stop codon position, S47 (reads the Figure 4 peptide table)
#   13     S51: sequences of the screened elements whose RNA folds S51 shows; the S51 page itself is the authors'
#          drawing (figure file structures.ai, copied as PDF + PNG preview; not redrawn, user decision 2026-12-04)
# Panels A-C of Figure 3 are drawings (constructs, screen design) and are taken from the authors' figure file.
# =============================================================================
set -euo pipefail
cd "$(dirname "$0")/.."
. config/paths.sh
RS="Rscript --vanilla"; D=5_experiments
O=$RESULTS/5_experiments; L=$RESULTS/logs
# inputs (working project, temporary location)
METADATA=1_input_data/metadata                    # static inputs (raw counts, luciferase readings, T7 record)
SCREEN_ASRUN_TABLE=$WP/data/inputs/scr-fig4/input/codon_rt_analysis_DGM.tsv   # original output of the statistics (check only)
GENE_SYMBOLS=$METADATA/screen_gene_symbols.tsv      # FlyBase gene ID -> gene symbol (made by 1_input_data/metadata/make_screen_gene_symbols.py)
CONSTRUCTS=$WP/config/fig3_screen_luciferase/luciferase_constructs.tsv  # luciferase constructs, panel I order
T3=$RESULTS/3_readthrough_prediction/catalogue/scored_candidates_T3.tsv
CONFIDENCE=$WP/config/suppl_wetlab/s27_s28_confidence.tsv          # S40/S41 confidence icons (transcribed from the paper)
AMINO_ACIDS=$WP/data/inputs/figures/amino_acids.tsv                 # codon -> amino acid (S47)
FIG3_PAGE=7_figures/static/bases/Figure3_base.pdf   # authors' final Figure 3 page (A-J)
LABEL=${SCR_ANALYSIS:-V06}

[ -e "$O" ] && { echo "STOP: $O already exists (nothing is overwritten)"; exit 1; }
for f in "$METADATA/T9_inputs.tsv.gz" "$METADATA/T7_curation.tsv" "$METADATA/T12.tsv" "$SCREEN_ASRUN_TABLE" "$GENE_SYMBOLS" "$CONSTRUCTS" "$T3" "$CONFIDENCE" "$AMINO_ACIDS" "$FIG4_PEPTIDE_CACHE" "$FIG3_PAGE"; do
  [ -s "$f" ] || { echo "STOP: input not found: $f"; exit 1; }; done
command -v "${RNAFOLD:-RNAfold}" >/dev/null || { echo "STOP: RNAfold (ViennaRNA) not found: install it or set RNAFOLD (needed for Suppl. Fig. S37)"; exit 1; }
mkdir -p "$O/data" "$O/stats" "$L"
step() { echo "[$(date +%T)] $*"; }
run()  { local log=$1; shift; "$@" >> "$L/5_$log.log" 2>&1 || { step "FAILED: see $L/5_$log.log"; exit 1; }; }

step "screen and luciferase inputs";        run tables     $RS $D/1_build_screen_inputs.R "$METADATA" "$O/data"
step "screen statistics (~1.5 min)";        run screen     $RS $D/2_screen_statistics.R "$O/data" "$O/stats" "$SCREEN_ASRUN_TABLE" "$METADATA/T9_published_statistics.tsv.gz"
step "Suppl. Tables T5, T6";               run screen     $RS $D/2b_assemble_screen_tables.R "$O/data" "$O/stats"
step "screen panel data (D-G)";             run screen     $RS $D/3_screen_panel_data.R "$O/data" "$O/stats" "$GENE_SYMBOLS"
step "CARYY motif";                run motif      $RS $D/4_caryy_motif.R "$O/data" "$O/stats"
step "luciferase statistics (H-J)";         run luciferase $RS $D/5_luciferase_statistics.R "$O/data" "$O/stats"
step "Figure 3 panels D-J";                 run figure3    $RS $D/6_figure3_panels.R "$O/stats" "$CONSTRUCTS" "$T3" "$LABEL" "$O/figure3"
step "Figure 3 published page + tier digits"; run figure3 $RS $D/6b_figure3_published_page.R "$O/figure3/panel_I_tier_marks.tsv" "$O/figure3/Figure3.pdf" "$LABEL" 7_figures/main/reference_layout_helpers.R "$FIG3_PAGE" --no-dagger
                                            run figure3 pdftoppm -r 150 -png -singlefile "$O/figure3/Figure3.pdf" "$O/figure3/Figure3"
step "boosting figure (main Fig. 6)";      run boosting $RS $D/15_boost_rtqpcr.R "$WP/data/inputs/rtqpcr/HEK_vs_S2_per_replicate.csv" $D/rtqpcr_original/SCR_boost_luc_vs_mRNA_paired.R "$O/boosting/rtqpcr"
                                            run boosting $RS $D/16_figure_boosting.R "$O/data/T12_luciferase.tsv" "$O/boosting/rtqpcr" 7_figures/static "$O/boosting"
S=$O/supplementary; SF=$O/supplementary_figures
step "readthrough vs reporter mRNA (Suppl. Fig. S43)"; run boosting $RS $D/17_readthrough_vs_mrna.R "$METADATA/readthrough_vs_mRNA_per_replicate.csv" "$O/readthrough_vs_mrna"
step "suppl. luciferase S38, S39, S42-S45, S49"; run suppl_luciferase $RS $D/7_suppl_luciferase_data.R "$O/data" "$S/luciferase" "$O/boosting/panelA_wells.tsv"
                                            run suppl_luciferase $RS $D/8_suppl_luciferase_figures.R "$S/luciferase" "$SF"
step "suppl. screen S35, S36, S40, S41";    run suppl_screen $RS $D/9_suppl_screen_data.R "$O/data" "$GENE_SYMBOLS" "$CONFIDENCE" "$S/screen"
                                            run suppl_screen $RS $D/10_suppl_screen_figures.R "$S/screen" "$SF"
step "suppl. proteomics S47";               run suppl_proteomics $RS $D/11_suppl_proteomics_mismatch_data.R "$FIG4_PEPTIDE_CACHE" "$AMINO_ACIDS" "$S/proteomics"
                                            run suppl_proteomics $RS $D/12_suppl_proteomics_mismatch_figure.R "$S/proteomics" "$SF"
step "suppl. S51 sequences";                run suppl_s39 $RS $D/13_suppl_s51_sequences.R "$O/data" "$CONFIDENCE" "$S/rnafold"
step "suppl. S51 and other static figures"; run suppl_s39 "$PYTHON" -I 7_figures/static/make_static_pages.py "$SF"
step "RNA structure, active vs inactive (Suppl. Fig. S37)"; run structure $RS $D/18_structure_active_inactive.R "$O/data" "$O/stats" "$O/structure"
                                            run structure $RS $D/19_structure_figure.R "$O/structure" "$O/structure/figure"
finish_step 5_experiments
step "done -> $O"
