# C02 manual selenoprotein entries (faithful mode input)

These are the transcripts Sps2 (FBtr0079998), BthD (FBtr0073806) and SelG (FBtr0073570). Their annotation was edited **by hand** so that the Sec UGA codon is read as a sense codon, not a stop (WB, "main orf annotation generation").

The original hand-made files are not available:
- `main_orf_selenoproteins.gtf`;
- `selenoproteins_region_downstream_second_orf.gtf`;
- the in-place edits.

The lines here were therefore **extracted verbatim**, with `grep`, from the published GTFs in `Readthrough_in_insects/genome_annotation_files/` (2026-12-02, with the user's approval). Each file and its source:

| File | Extracted from |
|---|---|
| `main_orf.gtf` | `main_orf_18_5utr_15_3utr_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf` |
| `main_second_orf_featurecounts.gtf` | `main_second_orf_CDS_appris_selected_one_transcript_per_gene_and_selenoproteins.gtf` |
| `second_orf.gtf` | `second_cds_ne_transcript_per_gene_6_5utr_0_3utr_with_selenoproteins.gtf` |
| `downstream_region.gtf` | `region_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_with_selenoproteins.gtf` |
| `downstream_114nt.gtf` | `114nt_downstream_second_stop_genomic_coordinate_corrected_selected_one_transcript_per_gene_selenoproteins.gtf` |

These lines are an input (a manual curation step), not a reproduced result.

## Notes on the hand edits (as described in the WB, plus what the lines show)
- **SelG:** the main ORF is not trimmed and there is no second ORF (two stops close together), so it is dropped in later steps.
- **Main ORF in the featureCounts file:** for Sps2 and BthD it is untrimmed, while the 18/15 file has it trimmed. The second ORF in the featureCounts file is not trimmed by 6 nt.
- **D6 (Likely a manual slip):** in `downstream_114nt.gtf` the regions start 30 nt (BthD) and 18 nt (Sps2) after the second stop. Every other transcript in that file starts at stop + 1, and in `downstream_region.gtf` both selenoproteins start at stop + 1.
  - Faithful mode keeps them as published.
  - Affects 2 genes, 114-nt counts only.
