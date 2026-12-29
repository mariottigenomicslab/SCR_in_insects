# ---------------------------------------------------------------------------
# Original script of the authors. Only the folder of the input files was changed: it was a fixed path and is now the
# folder SCR_LIBRARY_DATA, or the current folder. Nothing else was touched.
# ---------------------------------------------------------------------------
import re
import sys
from Bio import SeqIO

def find_stop_codon(sequence, stop_codons=("TAG", "TGA", "TAA")):
    """
    Find the first stop codon in frame 0.
    :param sequence: Nucleotide sequence.
    :param stop_codons: List of stop codons.
    :return: First stop codon found or 'None'.
    """
    for i in range(0, len(sequence) - 2, 3):
        codon = sequence[i:i+3]
        if codon in stop_codons:
            return codon
    return "None"

def process_fasta_files(input_files, output_file):
    """
    Process multiple FASTA files and classify sequences.
    :param input_files: List of input FASTA files.
    :param output_file: Output file path.
    """
    processed = []
    n = 0
    species = ["begin"]
    with open(output_file, "w") as out:
        out.write("nt_seq\tgene_id\tstop_codon\tlocation\tspecie\tis_control\tstructure_id\n")

        for file in input_files:
            for record in SeqIO.parse(file, "fasta"):
                seq_id = record.id
                seq_description = record.description
                sequence = str(record.seq).upper()

                if "droscr" in seq_id:
                    if "TTC" not in seq_description and "TAAA" not in seq_description:
                        gene_id = seq_description.split("__")[0].split()[1]
                        location = seq_description.split("__")[1]
                        specie = seq_description.split("__")[2].strip("\n")

                        stop_codon = find_stop_codon(sequence)
                        is_control = "no"
                        var = gene_id + "_" + location
                        if var not in processed or (specie == "dm6" and species[-1] != "dm6") or ("4400" in seq_id or "2925" in seq_id or "2028" in seq_id or "2031" in seq_id or "3737" in seq_id):
                            if gene_id == "FBgn0264090":
                                print(specie)
                                print(species[-1])
                            processed.append(var)
                            n += 1
                            structure_id = n
                        species.append(specie)
                        out.write(f"{sequence}\t{gene_id}\t{stop_codon}\t{location}\t{specie}\t{is_control}\t{structure_id}\n")

                    elif "TTC" in seq_description:
                        gene_id = seq_description.split("__")[0].split()[1]
                        location = seq_description.split("__")[1]
                        specie = seq_description.split("__")[2].split("_")[0]
                        stop_codon = "TTC"
                        is_control = "positive"
                        var = gene_id + "_" + location
                        if var not in processed:
                            processed.append(var)
                            n += 1
                            structure_id = n
                        out.write(f"{sequence}\t{gene_id}\t{stop_codon}\t{location}\t{specie}\t{is_control}\t{structure_id}\n")

                    elif "TAAA" in seq_description:
                        gene_id = seq_description.split("__")[0].split()[1]
                        location = seq_description.split("__")[1]
                        specie = seq_description.split("__")[2].split("_")[0]
                        stop_codon = "TAAA"
                        is_control = "negative"
                        var = gene_id + "_" + location
                        if var not in processed:
                            processed.append(var)
                            n += 1
                            structure_id = n
                        out.write(f"{sequence}\t{gene_id}\t{stop_codon}\t{location}\t{specie}\t{is_control}\t{structure_id}\n")

                elif "mm" in seq_id:
                    if "AMD1" not in seq_id:
                        gene_id = seq_id.split("_")[1]
                        location = "around_stop"
                        specie = "mmus"
                        stop_codon = find_stop_codon(sequence)
                        is_control = "no"
                        var = gene_id
                        if var not in processed:
                            processed.append(var)
                            n += 1
                            structure_id = n
                        out.write(f"{sequence}\t{gene_id}\t{stop_codon}\t{location}\t{specie}\t{is_control}\t{structure_id}\n")
                    else:
                        gene_id = seq_id.split("_")[1] + "0" + seq_id.split("_")[2]
                        location = "around_stop"
                        specie = "mmus"
                        stop_codon = find_stop_codon(sequence)
                        is_control = "no"
                        var = gene_id
                        if var not in processed:
                            processed.append(var)
                            n += 1
                            structure_id = n
                        out.write(f"{sequence}\t{gene_id}\t{stop_codon}\t{location}\t{specie}\t{is_control}\t{structure_id}\n")




import os
# Set the working directory to the path where the genome data is stored
os.chdir(
    os.environ.get("SCR_LIBRARY_DATA", ".")
)


output_file = 'full_library_stop_codons_structure_id.tsv'
input_files = ["full_library.fasta"]
process_fasta_files(input_files, output_file)
print(f"Processed {len(input_files)} files. Results saved to {output_file}")

