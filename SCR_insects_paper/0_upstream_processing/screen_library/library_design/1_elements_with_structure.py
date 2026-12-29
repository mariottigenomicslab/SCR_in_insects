# ---------------------------------------------------------------------------
# Original script of the authors. Only the folder of the input files was changed: it was a fixed path and is now the
# folder SCR_LIBRARY_DATA, or the current folder. Nothing else was touched.
# ---------------------------------------------------------------------------
import os
import warnings

import pandas as pd
import pyranges as pr
from pyaln import Alignment
from Bio import pairwise2
from pyaln.sequtils import sequence_identity
from Bio.pairwise2 import format_alignment


# Set the working directory to the path where the genome data is stored
os.chdir(
    os.environ.get("SCR_LIBRARY_DATA", ".")
)

# Open the file containing the selected genes and read the gene names into a list
with open(
    "SCR_genes.tsv"
) as f:
    selected_genes = [line.split()[0].strip("'") for line in f]
# Remove the first element from the list (it's not a gene name)
selected_genes.pop(0)

# Read the GTF file into a PyRanges object
pg = pr.read_gtf("RNAz_summary_maf_fasta_maf_rep1_edited_for_Marcos_script_custom.gtf")

# Read the GTF file into a pandas DataFrame
gtf_file_pd = pd.read_csv(
    "RNAz_summary_maf_fasta_maf_rep1_edited_for_Marcos_script_custom.gtf",
    sep="\t",
    header=None,
    names="Chromosome Source Feature Start End Score Strand Frame gene_info".split(),
)

# Split the 'gene_info' column into multiple columns
gtf_file_pd[
    [
        "trash1",
        "gene_id",
        "trash2",
        "transcript_id",
        "trash3",
        "RNAz_p_score",
        "trash4",
        "locus_id",
    ]
] = gtf_file_pd["gene_info"].str.split(" ", expand=True)

# Drop the unnecessary columns
gtf_file_pd = gtf_file_pd.drop(
    columns=["trash1", "trash2", "trash3", "trash4", "gene_info"]
)

# Remove the trailing semicolon from the 'gene_id', 'transcript_id', 'RNAz_p_score', and 'locus_id' columns
gtf_file_pd["gene_id"] = gtf_file_pd["gene_id"].str.rstrip(";")
gtf_file_pd["transcript_id"] = gtf_file_pd["transcript_id"].str.rstrip(";")
gtf_file_pd["RNAz_p_score"] = gtf_file_pd["RNAz_p_score"].str.rstrip(";")
gtf_file_pd["locus_id"] = gtf_file_pd["locus_id"].str.rstrip(";")

# Convert the 'RNAz_p_score' column to numeric
gtf_file_pd["RNAz_p_score"] = pd.to_numeric(gtf_file_pd["RNAz_p_score"])

# Convert the DataFrame to a PyRanges object
gtf_file__pr = pr.PyRanges(gtf_file_pd)

# Read the GTF file containing the CDS coordinates into a PyRanges object
pg_CDS = pr.read_gtf("CDS_local_coordinates.gtf")

# Read the GTF file containing the CDS coordinates into a pandas DataFrame
pd_CDS = pd.read_csv(
    "CDS_local_coordinates.gtf",
    sep="\t",
    header=None,
    names="transcript_id Source Feature Start_CDS End_CDS Score Strand Frame gene_id".split(),
)

# Split the 'gene_id' column into two columns
pd_CDS[["trash1", "gene_id"]] = pd_CDS["gene_id"].str.split(" ", expand=True)

# Drop the unnecessary column
pd_CDS = pd_CDS.drop(columns=["trash1",])

# Remove the trailing semicolon and the double quotes from the 'gene_id' column
pd_CDS["gene_id"] = pd_CDS["gene_id"].str.rstrip(";")
pd_CDS["gene_id"] = pd_CDS["gene_id"].str.replace(r'"', "")

# Drop the unnecessary columns
pd_CDS = pd_CDS.drop(
    columns=["Source", "Feature", "Score", "Strand", "Frame", "transcript_id"]
)

# Find the start and stop positions of the CDS for each gene
pd_CDS_start = pd_CDS.loc[pd_CDS.groupby("gene_id")["Start_CDS"].idxmin()]
pd_CDS_stop = pd_CDS.loc[pd_CDS.groupby("gene_id")["End_CDS"].idxmax()]

# Merge the start and stop positions into a single DataFrame
pd_CDS_start_stop = pd.merge(
    pd_CDS_start[["gene_id", "Start_CDS"]],
    pd_CDS_stop[["gene_id", "End_CDS"]],
    on="gene_id",
)

# Merge the DataFrame containing the gene information with the DataFrame containing the CDS start and stop positions
str_CDS_pd = pd.merge(gtf_file_pd, pd_CDS_start_stop, on="gene_id")

# Filter the DataFrame to include only the selected genes
str_CDS_pd = str_CDS_pd[str_CDS_pd["gene_id"].isin(selected_genes)]

# Sort the DataFrame by 'RNAz_p_score' and drop duplicate rows
str_CDS_pd = str_CDS_pd.sort_values("RNAz_p_score", ascending=False).drop_duplicates(
    ["gene_id", "Start", "End"]
)

# Convert the DataFrame to a PyRanges object
str_CDS_pr = pr.PyRanges(str_CDS_pd)
# Filter the PyRanges object to include only the rows with 'RNAz_p_score' > 0.8
str_CDS_pr = str_CDS_pr[str_CDS_pr.RNAz_p_score > 0.8]










def process_record(record):
    """
    This function processes a record from a file, extracting sequence and structure information.

    Parameters:
    record (str): A string representing a record from a file. The record should contain lines starting with '>'
                  which are considered as headers. The line after the header is considered as the sequence line and
                  the line after the sequence line is considered as the structure line.

    Returns:
    sequence_dic (dict): A dictionary where the keys are the headers (without the '>') and the values are the sequences.
    structure_dic (dict): A dictionary where the keys are the headers (without the '>') and the values are the structures.

    Note:
    If the structure line is not found due to an IndexError, the function will print the record and continue.
    If the sequence line or the structure line is None, they will not be added to their respective dictionaries.
    """

    # Split the record into lines
    lines = record.split("\n")

    # Initialize empty dictionaries for sequences and structures
    sequence_dic = {}
    structure_dic = {}

    # Initialize a variable to hold the current header

    # Iterate over the lines in the record
    for i, line in enumerate(lines):
        if line.startswith(">"):
            # If a header is encountered, capture the sequence two lines after
            header = line.strip().split()[0]
            # Get the sequence two lines after the header
            sequence_line = lines[i + 1]
            try:
                # Try to get the structure line
                structure_line = lines[i + 2].split()[0]
            except IndexError:
                # If the structure line is not found, print the record and continue
                print(record)
            if sequence_line is not None:
                # If the sequence line is not None, add it to the sequence dictionary
                sequence_dic[header] = sequence_line.strip()
            if structure_line is not None:
                # If the structure line is not None, add it to the structure dictionary
                structure_dic[header] = structure_line.strip()

    # Return the sequence and structure dictionaries
    return sequence_dic, structure_dic

def remove_species_with_too_similar_sequence(sorted_df):
    """
    This function selects species based on sequence identity.

    Parameters:
    sorted_df (DataFrame): A DataFrame containing sequence identity information. The DataFrame should have a column named 'seq_identity' and 'specie'.

    Returns:
    selected_species (list): A list of selected species. The species are selected based on the condition that 90% of species will have seq_identity less than a certain value (percentile). If the DataFrame has more than 3 rows, the percentile is calculated and species with seq_identity less than the percentile are selected. If the filtered DataFrame has more than 3 rows, the top 3 rows are selected. If the DataFrame has 3 or less rows, all species are selected.
    """

    percentile = sorted_df.seq_identity.quantile(0.9) if sorted_df.shape[0] > 3 else None
    sorted_df_filtered = sorted_df.loc[sorted_df["seq_identity"] <= percentile] if percentile else sorted_df
    excluded_species = sorted_df.loc[sorted_df["seq_identity"] > percentile]
    excluded_species = excluded_species["specie"].tolist()
    selected_rows = sorted_df_filtered if sorted_df_filtered.shape[0] > 3 else sorted_df
    selected_species = [e[1:] for e in selected_rows["specie"].tolist()]

    return selected_species, excluded_species

def find_stop_codon_indexes(sequence):
    """
    This function finds the indexes of stop codons in a sequence with the step 3 nt.

    Parameters:
    sequence (str): The sequence to search for stop codons.

    Returns:
    list: A list of indexes where stop codons are found.
    """

    stop_codons = ["TAA", "TAG", "TGA"]
    stop_codon_indexes = []

    for i in range(0, len(sequence), 3):
        codon = sequence[i : i + 3]
        if codon in stop_codons:
            stop_codon_indexes.append(i)

    return stop_codon_indexes

def get_indexes_per_each_stop_codon(sequence):
    """
    This function finds the indexes of stop codons in a sequence.

    Parameters:
    sequence (str): The sequence to search for stop codons.

    Returns:
    list: A list of indexes where stop codons are found.
    """

    stop_codons = ["TAA", "TAG", "TGA"]
    stop_codon_indexes = {}

    for i in range(0, len(sequence), 3):
        codon = sequence[i : i + 3]
        if codon in stop_codons:
            stop_codon_indexes[codon].append(i)

    return stop_codon_indexes

def find_restriction_sites_indexes(sequence):
    """
    This function finds the indexes of restriction sites in a sequence.

    Parameters:
    sequence (str): The sequence to search for restriction sites.

    Returns:
    dict: A dictionary where the keys are the restriction sites and the values are lists of indexes where the restriction sites are found.
    """

    sites = ["GATATC", "GCGGCCGC"]
    sites_indexes = {}
    for site_var in sites:
        for i in range(0, len(sequence) - 1):
            region_to_check = sequence[i : i + len(site_var)]
            if region_to_check == site_var:
                if site_var not in sites_indexes:
                    sites_indexes[site_var] = [i]
                else:
                    sites_indexes[site_var].append(i)
    print(sites_indexes)
    return sites_indexes

def extension_up_to_certain_length(full_seq, start, end, length_threshold, region_type):
    """
    This function extends a sequence up to a certain length.

    Parameters:
    full_seq (str): The full sequence.
    start (int): The start index of the sequence to extend.
    end (int): The end index of the sequence to extend.
    length_threshold (int): The length to extend the sequence to.

    Returns:
    tuple: A tuple containing the start and end indexes of the extended sequence.

    Note:
    The function extends the sequence symmetrically until the sequence length reaches the length threshold. If the sequence cannot be extended up to the length threshold, a NameError is raised.
    """

    sequence_length = len(full_seq)
    window_length = end - start
    print("the length of the seq before length extension: " + str(window_length))
    initial_start = start
    initial_end = end

    print("whole transcript length" + str(sequence_length))

    print("initial_start" + str(initial_start))
    print("initial_end" + str(initial_end))

    extension = length_threshold - window_length
    print("seq needs to be extended by adding  " + str(extension) + " nt more")
    # Extend the coding region symmetrically until the sequence length reaches length_threshold

    if start - extension / 2 > 0 and end + extension / 2 <= sequence_length: # we can extend to the left and to the right
        extension_before = extension // 2 #more or less we will extend to the same length to the right and to the left
        extension_before = extension_before - (extension_before % 3) #extension should be in frame
        extension_after = extension - extension_before

        print("I have enough length to extend to the left and to the right")

    elif start - extension / 2 > 0 and end + extension / 2 > sequence_length: # we can extend to the left but not to the right
        max_possible_shift = sequence_length - end #how much we can shift to the right
        max_possible_shift_divided_by_three = max_possible_shift - (
            max_possible_shift % 3
        ) # we need to shift in frame

        extension_before = extension - max_possible_shift_divided_by_three
        extension_after = max_possible_shift_divided_by_three

        print("I have enough length to extend to the left but not to the right")

    elif start - extension / 2 < 0 and end + extension / 2 <= sequence_length: # we can extend to the right but not to the left
        max_possible_shift_divided_by_three = start - (start % 3)

        extension_before = max_possible_shift_divided_by_three
        extension_after = extension - extension_before

        print("I have enough length to extend to the right but not to the left")
    else:
        print("I cannot extend to the left and to the right")
        return None, None

    start_in_frame_extended = start - extension_before
    stop_in_frame_extended = end + extension_after

    print("need to add before stop: " + str(extension_before))
    print("need to add after stop: " + str(extension_after))

    # print(start_in_frame_extended, stop_in_frame_extended)
    # print(full_seq[start_in_frame_extended:stop_in_frame_extended])

    extended_window = full_seq[start_in_frame_extended:stop_in_frame_extended]
    print("extended window iteration 1:")
    print(extended_window)


    ###check if there is a stop codon in the extension region (from inital end to stop_in_frame_extended)

    stop_codon_indexes = find_stop_codon_indexes(extended_window)
    stop_codon_indexes_in_right_extension = find_stop_codon_indexes(full_seq[initial_end:stop_in_frame_extended])
    if region_type == "CDS_UTR":
        if len(stop_codon_indexes) > 1: #here could be that second stop appeared after extension and then we need to do different extension. but if the stop inside the structure we will mutate the stop later
            print(stop_codon_indexes)
            #second stop is in extension region
            if len(stop_codon_indexes_in_right_extension) > 0: #second stop is in the extension region
                print("second stop is in the extension region")
                truncated_sequence_without_second_stop = full_seq[
                    : initial_end
                    + stop_codon_indexes_in_right_extension[0]]

                print("length of the original sequence ")
                print(len(full_seq))

                print("length of the sequence without second stop")
                print(len(truncated_sequence_without_second_stop))

                stop_codon_indexes = find_stop_codon_indexes(truncated_sequence_without_second_stop)
                print("how many stops in the truncated sequence")
                print(stop_codon_indexes)
                print("This is seq that i truncated to remove second stop")
                print(truncated_sequence_without_second_stop)

                (
                    start_in_frame_extended,
                    stop_in_frame_extended,
                ) = extension_up_to_certain_length(
                    truncated_sequence_without_second_stop, start, end, 129, region_type
                )
                print(
                    "here I worked twice because there is a second stoparised after extension"
                )

            else: #second stop is in the structure
                start_in_frame_extended = start_in_frame_extended
                stop_in_frame_extended = stop_in_frame_extended

    elif region_type == "CDS":
        if len(stop_codon_indexes) >= 1: #here could be that second stop appeared after extension and then we need to do different extension. but if the stop inside the structure we will mutate the stop later
            print(stop_codon_indexes)
            #second stop is in extension region
            if len(stop_codon_indexes_in_right_extension) > 0: #second stop is in the extension region
                print("second stop is in the extension region")
                truncated_sequence_without_second_stop = full_seq[
                    : initial_end
                    + stop_codon_indexes_in_right_extension[0]]

                print("length of the original sequence ")
                print(len(full_seq))

                print("length of the sequence without second stop")
                print(len(truncated_sequence_without_second_stop))

                stop_codon_indexes = find_stop_codon_indexes(truncated_sequence_without_second_stop)
                print("how many stops in the truncated sequence")
                print(stop_codon_indexes)
                print("This is seq that i truncated to remove second stop")
                print(truncated_sequence_without_second_stop)

                (
                    start_in_frame_extended,
                    stop_in_frame_extended,
                ) = extension_up_to_certain_length(
                    truncated_sequence_without_second_stop, start, end, 129, region_type
                )
                print(
                    "here I worked twice because there is a second stoparised after extension"
                )

            else: #second stop is in the structure
                start_in_frame_extended = start_in_frame_extended
                stop_in_frame_extended = stop_in_frame_extended

    else:
        stop_codon_indexes = find_stop_codon_indexes(extended_window)
        stop_codon_indexes_in_left_extension = find_stop_codon_indexes(full_seq[start_in_frame_extended:initial_start])

        if len(stop_codon_indexes) >= 1: #here could be that second stop appeared after extension and then we need to do different extension. but if the stop inside the structure we will mutate the stop later
            print(stop_codon_indexes)
            #second stop is in extension region
            if len(stop_codon_indexes_in_left_extension) > 0: #second stop is in the extension region
                print("second stop is in the extension region")
                truncated_sequence_without_second_stop = full_seq[
                    start_in_frame_extended + stop_codon_indexes_in_left_extension[0] + 3 : ]

                print("length of the original sequence ")
                print(len(full_seq))

                print("length of the sequence without second stop")
                print(len(truncated_sequence_without_second_stop))

                stop_codon_indexes = find_stop_codon_indexes(truncated_sequence_without_second_stop)
                print("how many stops in the truncated sequence")
                print(stop_codon_indexes)
                print("This is seq that i truncated to remove second stop")
                print(truncated_sequence_without_second_stop)

                set_point = start_in_frame_extended + stop_codon_indexes_in_left_extension[0] + 3
                new_start = initial_start -set_point
                new_end =  initial_end -set_point

                try:
                    (
                        start_in_frame_extended,
                        stop_in_frame_extended,
                    ) = extension_up_to_certain_length(
                        truncated_sequence_without_second_stop, new_start, new_end, 129, region_type
                    )
                    print(
                        "here I worked twice because there is a second stoparised after extension"
                    )

                    start_in_frame_extended = start_in_frame_extended + set_point
                    stop_in_frame_extended = stop_in_frame_extended + set_point
                except TypeError:
                    print("Cannot extend up to this length even after trying")
                    return None, None

            else: #second stop is in the structure
                start_in_frame_extended = start_in_frame_extended
                stop_in_frame_extended = stop_in_frame_extended







    if (stop_in_frame_extended - start_in_frame_extended) > sequence_length: ####crap transcript
        #raise NameError("Cannot extend up to this length even after trying")
        print("Cannot extend up to this length even after trying")
        return None, None
    else:
        assert (stop_in_frame_extended - start_in_frame_extended) %3 == 0, "The extension is not in frame"
        return start_in_frame_extended, stop_in_frame_extended

def calc_score_identity(structure_ali, sequence_ali, self_species_lst, excluded_species):
    """
    This function calculates the sequence and structure identity of a given alignment.

    Parameters:
    structure_ali (Alignment): An Alignment object containing the structure alignment.
    sequence_ali (Alignment): An Alignment object containing the sequence alignment.
    self_species_lst (list): A list of species to be used as reference for the calculation.

    Returns:
    sorted_df (DataFrame): A DataFrame containing the sequence identity, structure identity, and score identity for each species. The DataFrame is sorted by score identity in descending order.

    Note:
    The function calculates the sequence and structure identity by comparing each species in the alignment to the species in self_species_lst. The score identity is calculated as 1 * structure identity - 0.5 * sequence identity.
    """

    #exclude species from ali
    sequence_ali = sequence_ali[[i for i in sequence_ali.names() if i not in excluded_species], :]
    structure_ali = structure_ali[[i for i in structure_ali.names() if i not in excluded_species], :]

    # Calculate the sequence identity
    self_ali_seq = sequence_ali[self_species_lst, :]
    target_ali_seq = sequence_ali[[i for i in sequence_ali.names() if i not in self_species_lst], :]

    seq_identity = self_ali_seq.score_similarity(gaps="n", metrics="i", targets=target_ali_seq)

    self_ali_str = structure_ali[self_species_lst, :]
    target_ali_str = structure_ali[[i for i in structure_ali.names() if i not in self_species_lst], :]

    # Calculate the structure identity
    str_identity = self_ali_str.score_similarity(gaps="n", metrics="i", targets=target_ali_str)

    # Add the species as a column in the identity dataframes
    str_identity["specie"] = str_identity.index
    seq_identity["specie"] = seq_identity.index

    # Merge the sequence and structure identity dataframes
    seq_str_identity = pd.merge(seq_identity, str_identity, on="specie")

    # Rename the columns
    seq_str_identity.columns = ["seq_identity", "specie", "str_identity"]

    # Calculate the score identity
    seq_str_identity["score_ident"] = seq_str_identity.apply(
        lambda x: 1 * x["str_identity"] - 0.5 * x["seq_identity"], axis=1
    )


    # Apply the mask to the dataframe and sort it by score identity
    sorted_df = seq_str_identity.sort_values(
        by=["score_ident"], ascending=[False]
    )
    print(sorted_df)
    return sorted_df

def mutate_restriction_site(sequence, site_replacements):
    """
    This function replaces restriction sites in a sequence with specified replacements.

    Parameters:
    sequence (str): The sequence in which to replace restriction sites.
    site_replacements (dict): A dictionary where the keys are the restriction sites to be replaced and the values are the replacements.

    Returns:
    tuple: A tuple containing the modified sequence, a tag indicating which sites were mutated, and a detailed tag indicating the indexes of the mutated sites.

    Note:
    The function first finds the indexes of restriction sites in the sequence. Then, for each site in site_replacements, if the site is in the sequence, the function replaces the site with its corresponding replacement in site_replacements. The function also constructs a tag indicating which sites were mutated and a detailed tag indicating the indexes of the mutated sites.
    """

    tag = "mutation of "
    detailed_tag = ""
    rest_sites_indexes = find_restriction_sites_indexes(sequence)
    for site in site_replacements:
        if site in sequence:
            sequence = sequence.replace(site, site_replacements[site])
            tag = tag + site + "/"
            detailed_tag = detailed_tag + str(rest_sites_indexes[site]) + "/"
    return sequence, tag, detailed_tag

def replace_stop_codon(sequence, stop_codon_replacement, index_to_avoid_replacement):
    tag = "mutation of "
    detailed_tag = ""

    for stop in stop_codon_replacement:
        for i in range(0, len(sequence), 3):
            if i != index_to_avoid_replacement:
                if sequence[i:i + 3] == stop:
                    tag = tag + stop + "_to_" + stop_codon_replacement[sequence[i:i + 3]] + "/"
                    detailed_tag = detailed_tag + str(i) + "/"
                    sequence = sequence[:i] + stop_codon_replacement[sequence[i:i + 3]] + sequence[i + 3:]
    return sequence, tag, detailed_tag

def final_check_on_stop_codons(sequence, stop_codons):
    stop_codon_indexes = find_stop_codon_indexes(sequence)
    if len(stop_codon_indexes) != 1:
        # print("Sequence", i, "has", len(stop_codon_indexes), "stop codons")
        # print(final_sequences_to_test[i][1])
        # print(final_sequences_to_test[i][0])
        raise TypeError("not a 1 stop here, may be more, may be none")
    else:
        stop_codon = sequence[stop_codon_indexes[0]: stop_codon_indexes[0] + 3]
        if stop_codon not in stop_codons:
            # print("Sequence", i, "has an invalid stop codon:", stop_codon)
            raise TypeError("The stop codon is not valid")

    return sequence

def replace_native_stop_codon (seq, index_stop_codon, replacement):
    """
    This function replaces the stop codon in a sequence with a specified replacement.

    Parameters:
    seq (str): The sequence in which to replace the stop codon.
    index_stop_codon (int): The index of the stop codon in the sequence.
    replacement (str): The replacement sequence.

    Returns:
    str: The modified sequence.
    """

    return seq[:index_stop_codon] + replacement + seq[index_stop_codon + 3:]

def check_Stop_codon_in_alignment(transcript_ali, position_in_ali_stop_codon_start, position_in_ali_stop_codon_stop, sp_var):

    stop_codon_per_specie = (
        transcript_ali[
        :, position_in_ali_stop_codon_start:position_in_ali_stop_codon_stop
        ]
        .get_seq(sp_var)
        .upper()
    )

    # Remove gaps from the stop codon sequence and get the first 3 characters
    stop_codon_per_specie = stop_codon_per_specie.replace("-", "")[0:3]
    print("stop_codon " + stop_codon_per_specie)

    # If the stop codon sequence is less than 3 characters, it means that there are gaps in the region of dm6 stop codon
    if len(stop_codon_per_specie) < 3:
        # Get the position of the stop codon in the sequence
        temp_sp_position_in_seq_stop = transcript_ali.position_in_seq(
            sp_var, position_in_ali_stop_codon_start
        )

        # Get the sequence and remove gaps
        sequence = transcript_ali.get_seq(sp_var).upper()
        sequence_without_gaps = sequence.replace("-", "")

        # Get the stop codon from the sequence without gaps
        stop_codon_per_specie = sequence_without_gaps[
                                temp_sp_position_in_seq_stop: temp_sp_position_in_seq_stop + 3
                                ]
        print("stop codon aligned but has gaps probably. seq after gaps removal + 3nt" + stop_codon_per_specie)

    return stop_codon_per_specie

def get_native_stop_context (transcript_ali, position_in_ali_stop_codon_start,  sp_var):



    # Get the position of the stop codon in the sequence
    temp_sp_position_in_seq_stop = transcript_ali.position_in_seq(
        sp_var, position_in_ali_stop_codon_start
    )

    # Get the sequence and remove gaps
    sequence = transcript_ali.get_seq(sp_var).upper()
    sequence_without_gaps = sequence.replace("-", "")

    # Get the stop codon from the sequence without gaps
    native_stop_codon_context = sequence_without_gaps[
                             temp_sp_position_in_seq_stop - 6: temp_sp_position_in_seq_stop + 9
                            ]

    stop_codons = ["TAA", "TAG", "TGA"]
    #check hoe many stop codons in the context
    stop_codon_indexes = find_stop_codon_indexes(native_stop_codon_context)
    if len(stop_codon_indexes) > 1:
        #additional stop codon in the context need to mutate

        #find the stop codon that is not the original stop codon
        index_of_native_stop_codon = 6
        mutation_pattern = {"TAA": "TTA", "TAG": "TAT", "TGA": "TTA"}

        native_stop_codon_context, tag, detailed_tag = replace_stop_codon(
                    native_stop_codon_context,
                    mutation_pattern,
                    index_of_native_stop_codon)

        tag = "/;" + "only_for_native_stop_codon_context_" + tag +  "/;/"
        detailed_tag ="/;" +  "only_for_native_stop_codon_context_" + detailed_tag +  "/;/"
    else:
        tag = ""
        detailed_tag = ""

    return native_stop_codon_context, tag, detailed_tag

def create_library(coordinates_of_selected_structure, region_type, replace_native_stop):
    # List of species
    sp_list = []

    # List to store final sequences to test
    final_sequences_to_test = []


    site_replacements = {"GATATC": "GAAATC", "GCGGCCGC": "GCAGCCGC"}
    restriction_sites = ["GATATC", "GCGGCCGC"]

    # List of restriction sites



    multiple_stops = []
    restriction_site_mutation = []
    no_mutation = []
    stop_codon_mutation = []
    stop_codons = ["TAA", "TAG", "TGA"]

    stop_num = 0
    # Iterate over each gene in the list of selected windows
    for gene_var in coordinates_of_selected_structure["gene_id"].tolist(): # for gene_clu_var  in gene_id_and_cluster
        # gene_var = gene_clu_var.split("_")[0]

        #if gene_var == "FBgn0000504" and stop_num == 0:
        #   stop_num = 1
        #elif gene_var != "FBgn0000504" and stop_num == 0:
        #   continue
        #else:
        #   break


        ###########################work with dm6 seq############################################
        # Get the selected window for the current gene
        if_window_in_selected = coordinates_of_selected_structure[(coordinates_of_selected_structure.gene_id == gene_var)]
        # Get the list of windows for the current gene
        windows_list = if_window_in_selected.locus_id.tolist()
        windows_list = list(map(lambda x: str(x).replace("window", ""), windows_list))
        windows_list = [int(x) for x in windows_list] #here i have one window per gene or one str per gene
        #assert that there is only onw window in the list
        assert len(windows_list) == 1, "There is more than one window for the gene"



        # Try to create an alignment from the fasta file
        try:
            transcript_ali = Alignment(
                open(
                    "from_maf_to_fasta/"
                    + gene_var
                    + ".fasta"
                ),
                fileformat="fasta",
            )

        # If the file is not found, try to create an alignment from the reverse fasta file
        except FileNotFoundError:
            transcript_ali = Alignment(
                open(
                    "from_maf_to_fasta/"
                    + gene_var
                    + ".rev.fasta"
                ),
                fileformat="fasta",
            )

        # Iterate over each sequence in the alignment
        for seq_var_name, seq_var_sequence in transcript_ali:
            # If the sequence name is "dm6"
            if seq_var_name == "dm6":
                # Convert the sequence to upper case and remove gaps
                dm6_seq = seq_var_sequence.upper()
                dm6_seq_without_gaps = dm6_seq.replace("-", "")

        # Get the PyRanges object for the current gene
        window_coord = str_CDS_pr[str_CDS_pr.gene_id == gene_var].df
        print(window_coord)

        # Correct the coordinates to have output in sequence as in file gene_ID.rnaz
        raw_sequence_of_window = dm6_seq_without_gaps[
            window_coord["Start"].iloc[0] - 1 :window_coord["End"].iloc[0] - 2
        ]

        length_of_window = len(raw_sequence_of_window)
        print("raw window length:")
        print(length_of_window)

        print("raw window sequence:")
        print(raw_sequence_of_window)

        # Do in frame extension

        five_prime_from_stop = (window_coord["End_CDS"].iloc[0] - 3) - (
            window_coord["Start"].iloc[0] - 1
        )

        print("five_prime_from_stop:")
        print(five_prime_from_stop)

        if five_prime_from_stop % 3 != 0:
            extension = 3 - five_prime_from_stop % 3
            start_in_frame_extended = window_coord["Start"].iloc[0] - 1 - extension
        else:
            start_in_frame_extended = window_coord["Start"].iloc[0] - 1


        three_prime_from_stop = (window_coord["End"].iloc[0] - 2) - (
            window_coord["End_CDS"].iloc[0]
        )

        print("three_prime_from_stop:")
        print(three_prime_from_stop)

        if three_prime_from_stop % 3 != 0:
            extension = three_prime_from_stop % 3
            stop_in_frame_extended = window_coord["End"].iloc[0] - 2 + 3 - extension
        else:
            stop_in_frame_extended = window_coord["End"].iloc[0] - 2

        sequence_of_window_in_frame = dm6_seq_without_gaps[
            start_in_frame_extended:stop_in_frame_extended
        ]

        print("in-frame window sequence:")
        print(sequence_of_window_in_frame)

        print("in-frame window length:")
        print(len(sequence_of_window_in_frame))

        (start_in_frame_extended_fixed_length, stop_in_frame_extended_fixed_length,) = extension_up_to_certain_length(
            dm6_seq_without_gaps, start_in_frame_extended, stop_in_frame_extended, 129, region_type
        )

        #check if it is not none

        if start_in_frame_extended_fixed_length is None:
            #move to another gene
            continue

        sequence_of_window_in_frame_fixed_length = dm6_seq_without_gaps[
            start_in_frame_extended_fixed_length:stop_in_frame_extended_fixed_length
        ]

        print("in-frame window sequence with correct length:")
        print(sequence_of_window_in_frame_fixed_length)

        print("in-frame window length with correct length:")
        print(len(sequence_of_window_in_frame_fixed_length))

        delta_before_stop = (
                window_coord["End_CDS"].iloc[0] - 3 - start_in_frame_extended_fixed_length
        )
        delta_after_stop = stop_in_frame_extended_fixed_length - (window_coord["End_CDS"].iloc[0])

        print(
            "before stop length: ",
            delta_before_stop,
        )
        print(
            "after stop length: ",
            delta_after_stop,
        )

        length_before_removing_stops = len(sequence_of_window_in_frame_fixed_length)

        print("length before removing stops: ", length_before_removing_stops)


        #i want to knwo where in sequence_of_window_in_frame_fixed_length is the start and the stop of structure

        start_of_structure_relative_to_transcript = window_coord["Start"].iloc[0] - 1
        stop_of_structure_relative_to_transcript = window_coord["End"].iloc[0] - 2
        start_of_structure_relative_to_extended_window = start_of_structure_relative_to_transcript - start_in_frame_extended_fixed_length
        stop_of_structure_relative_to_extended_window = stop_of_structure_relative_to_transcript - start_in_frame_extended_fixed_length

        print(sequence_of_window_in_frame_fixed_length[start_of_structure_relative_to_extended_window:stop_of_structure_relative_to_extended_window])
        print(raw_sequence_of_window )
        assert raw_sequence_of_window  == sequence_of_window_in_frame_fixed_length[start_of_structure_relative_to_extended_window:stop_of_structure_relative_to_extended_window], "The sequence of the structure is not the same as in the raw sequence of the window"

        print("start of structure relative to transcript: ", start_of_structure_relative_to_transcript)
        print("stop of structure relative to transcript: ", stop_of_structure_relative_to_transcript)
        print("start of structure relative to extended window: ", start_of_structure_relative_to_extended_window)
        print("stop of structure relative to extended window: ", stop_of_structure_relative_to_extended_window)

        print("sequence of the structure in the extended window:")
        print(sequence_of_window_in_frame_fixed_length[start_of_structure_relative_to_extended_window:stop_of_structure_relative_to_extended_window])



        # Count how many stops are in the final version of the structure and check if there is a second stop

        stop_codon_indexes = find_stop_codon_indexes(sequence_of_window_in_frame_fixed_length)
        print("indexes of stops: " + str(stop_codon_indexes))





        ###########################work with species############################################

        # Define the input file path
        input_file = (
            "RNAz_output_all_genes_maf_fasta_maf_rep1/"
            + gene_var
            + ".rnaz"
        )

        # Open the input file and read the data
        with open(input_file, "r") as file:
            data = file.read()

        # Split the data into records
        records = data.split(
            "############################  RNAz 2.1.1  ##############################"
        )

        # Iterate over each record
        for i, record in enumerate(records):
            # If the record index is in the list of windows
            if i in windows_list:
                print("window number: " + str(i))
                print(str(windows_list))
                # If the record is not empty
                if record.strip():
                    # Process the record to get the sequence and structure dictionaries
                    sequence_dic, structure_dic = process_record(record)

                    # Create an alignment from the sequence dictionary
                    ali_seq = Alignment(list(sequence_dic.items())[:-1])
                    print(ali_seq)

                    #compare raw sequence of window with the sequence from the ali_seq for dm6 and change U to T


                    if raw_sequence_of_window != ali_seq.get_seq(">dm6").replace("U", "T").replace("-", ""):
                        print("dm6 sequence from alignment is different from the raw sequence of the window")
                        print("dm6 sequence from alignment")
                        print(ali_seq.get_seq(">dm6"))
                        print("raw sequence of the window")
                        print(raw_sequence_of_window)
                        raise NameError("dm6 sequence from alignment is different from the raw sequence of the window")

                    # Create an alignment from the structure dictionary
                    ali_str = Alignment(list(structure_dic.items())[:-1])

                    structure_dm6 = ali_str.get_seq(">dm6").replace("-", "")
                    print(ali_str)





        n = 0

        stop_codons = ["TAA", "TAG", "TGA"]

        if region_type == "CDS_UTR":

            selected_species = [">dm6"]
            excluded_species = []

            sorted_df_identity_score = calc_score_identity(ali_str, ali_seq, list(set(selected_species)), [])
            species_to_test, too_similar_species = remove_species_with_too_similar_sequence(sorted_df_identity_score)
            excluded_species = excluded_species + too_similar_species

            ####visualize species ali before any manipulations

            sp_list = ["dm6"] + species_to_test

            print("here is the order of the species ", sp_list)


            position_in_ali_stop_codon_start = transcript_ali.position_in_ali(
                "dm6", window_coord["End_CDS"].iloc[0] - 3
            )
            position_in_ali_stop_codon_stop = transcript_ali.position_in_ali(
                "dm6", window_coord["End_CDS"].iloc[0]
            )

            print(
                transcript_ali[
                sp_list, position_in_ali_stop_codon_start:position_in_ali_stop_codon_stop,
                ]
            )

            while len(set(selected_species)) != 4 and (len(set(selected_species)) + len(set(excluded_species)) )!=ali_str.n_seqs(): #n <= 4:
                n+=1
                print("iteration " + str(n))

                sorted_df_identity_score = calc_score_identity(ali_str, ali_seq, list(set(selected_species)),
                                                               list(set(excluded_species)))
                if n == 1:

                    sp_var = "dm6"
                    print("iteration " + str(n))
                    print("analysing " + sp_var + " specie")


                else:
                    species_to_test = [e[1:] for e in sorted_df_identity_score["specie"].tolist()]
                    print(species_to_test)
                    sp_var = species_to_test[0]
                    print("iteration " + str(n))
                    print("analysing " + sp_var + " specie")


                stop_codon_per_specie = check_Stop_codon_in_alignment(transcript_ali, position_in_ali_stop_codon_start, position_in_ali_stop_codon_stop, sp_var)

                # If the stop codon is valid
                if stop_codon_per_specie in stop_codons:
                    if sp_var == "dm6":
                        dm6_stop_codon = stop_codon_per_specie
                    print("stop codon is valid")
                        # Get the position of the stop codon in the sequence
                    temp_sp_position_in_seq_stop = transcript_ali.position_in_seq(
                            sp_var, position_in_ali_stop_codon_start
                        )
                    print(" position of stop relative to"  + sp_var +  " sequence " + str(temp_sp_position_in_seq_stop))
                     # Calculate the extended stop position
                    temp_sp_str_stop_extended = (
                            temp_sp_position_in_seq_stop + delta_after_stop + 3
                        )
                    print(" position of extended stop relative to"  + sp_var +  " sequence "  + str(temp_sp_str_stop_extended))
                    # Calculate the extended start position
                    temp_sp_str_start_extended = (
                            temp_sp_position_in_seq_stop - delta_before_stop
                        )
                    print(" position of extended start relative to"  + sp_var +  "sequence "  + str(temp_sp_str_start_extended))
                    # Get the sequence and remove gaps
                    sequence = transcript_ali.get_seq(sp_var).upper()
                    sequence_without_gaps = sequence.replace("-", "")


                    # Get the final sequence from the sequence without gaps
                    final_seq = sequence_without_gaps[
                            temp_sp_str_start_extended:temp_sp_str_stop_extended
                        ]


                    original_final_seq = final_seq

                    print("final sequence of structure from " + sp_var + ": " + final_seq)
                    # Find the stop codon indexes in the final sequence
                    stop_codon_indexes = find_stop_codon_indexes(final_seq) # rename

                    print("indexes of stops: " + str(stop_codon_indexes))
                    # Get the length of the final sequence before removing stops
                    length_before_removing_stops = len(final_seq)
                    print("how many stops in structure: " + str(len(stop_codon_indexes)))
                        # If there is more than one stop codon in the final sequence
                    if len(final_seq) % 3 != 0:
                        print(sp_var)
                        warnings.warn(
                            "structure for another specie is not in frame. i will change specie"
                            )
                        excluded_species.append(">" + sp_var)
                    elif len(final_seq) != 129:
                        print(sp_var)
                        warnings.warn(
                            "structure for another specie is not in frame. i will change specie"
                            )
                        excluded_species.append(">" + sp_var)
                    else:
                        if len(stop_codon_indexes) == 1:
                            if region_type == "CDS_UTR":
                                print("only one stop in other drosophilas")
                                if all(site not in final_seq for site in site_replacements):
                                    print("no restriction sites")
                                    final_check_on_stop_codons(final_seq, stop_codons)
                                    final_sequences_to_test.append([gene_var, sp_var, final_seq, original_final_seq, "no mutation", "", start_in_frame_extended_fixed_length, stop_in_frame_extended_fixed_length,
                                                                    stop_codon_indexes[0], structure_dm6, start_of_structure_relative_to_extended_window, stop_of_structure_relative_to_extended_window, windows_list[0], stop_codon_indexes[0]])
                                    selected_species.append(">" + sp_var)

                                    if replace_native_stop == True:
                                        if sp_var == "dm6":
                                            # change native stop codon to another stops codons

                                            native_stop_codon = final_seq[
                                                                stop_codon_indexes[0]:stop_codon_indexes[0] + 3]

                                            other_stop_codons = [stop for stop in stop_codons if
                                                                 stop != native_stop_codon]

                                            for stop in other_stop_codons:
                                                new_stop_sequence = replace_native_stop_codon(final_seq,
                                                                                              stop_codon_indexes[0],
                                                                                              stop)
                                                final_sequences_to_test.append(
                                                    [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                     "alternative stop" + stop, "",
                                                     start_in_frame_extended_fixed_length,
                                                     stop_in_frame_extended_fixed_length,
                                                     stop_codon_indexes[0], structure_dm6,
                                                     start_of_structure_relative_to_extended_window,
                                                     stop_of_structure_relative_to_extended_window, windows_list[0],
                                                     stop_codon_indexes[0]])



                                    no_mutation.append(gene_var)
                                else:
                                    print("mutation of restriction sites")
                                    final_seq_mutated, tag, detailed_tag = mutate_restriction_site(final_seq, site_replacements)
                                    final_check_on_stop_codons(final_seq_mutated, stop_codons)
                                    final_sequences_to_test.append([gene_var, sp_var, final_seq_mutated, original_final_seq, tag, detailed_tag, start_in_frame_extended_fixed_length, stop_in_frame_extended_fixed_length,
                                                                    stop_codon_indexes[0], structure_dm6, start_of_structure_relative_to_extended_window, stop_of_structure_relative_to_extended_window, windows_list[0], stop_codon_indexes[0]])
                                    selected_species.append(">" + sp_var)


                                    if replace_native_stop == True:
                                        if sp_var == "dm6":
                                            # change native stop codon to another stops codons

                                            native_stop_codon = final_seq_mutated[
                                                                stop_codon_indexes[0]:stop_codon_indexes[0] + 3]

                                            other_stop_codons = [stop for stop in stop_codons if
                                                                 stop != native_stop_codon]

                                            for stop in other_stop_codons:
                                                new_stop_sequence = replace_native_stop_codon(final_seq_mutated,
                                                                                              stop_codon_indexes[0],
                                                                                              stop)
                                                final_sequences_to_test.append(
                                                    [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                     tag + "/" + "alternative stop" + stop, detailed_tag,
                                                     start_in_frame_extended_fixed_length,
                                                     stop_in_frame_extended_fixed_length,
                                                     stop_codon_indexes[0], structure_dm6,
                                                     start_of_structure_relative_to_extended_window,
                                                     stop_of_structure_relative_to_extended_window, windows_list[0],
                                                     stop_codon_indexes[0]])

                                    restriction_site_mutation.append(gene_var)







                        elif len(stop_codon_indexes) > 1:
                            print("more than one stop in other drosophilas")
                            multiple_stops.append(gene_var)
                            #here I need to find index of stop that is aligned to dm6 stop

                            #for each stop get the coordinates of it in alignment

                            #seq_before_stop = sequence_without_gaps[
                             #           temp_sp_str_start_extended:temp_sp_position_in_seq_stop]

                            #stop_codon_indexes_before_aligned_stop = find_stop_codon_indexes(seq_before_stop)

                            aligned_stop_index = delta_before_stop
                            mutation_patterns = [{"TAA": "TTA", "TAG": "TAT", "TGA": "TTA"},
                                                 {"TAA": "TAT", "TAG": "TGG", "TGA": "TGG"}]

                            for mutation_pattern in mutation_patterns:
                                sequence_stop_codon_mutated, tag_stop, detailed_tag_stop = replace_stop_codon(final_seq,
                                                                                                              mutation_pattern,
                                                                                                              aligned_stop_index)


                                if all(site not in sequence_stop_codon_mutated for site in site_replacements):

                                    final_check_on_stop_codons(sequence_stop_codon_mutated, stop_codons)


                                    final_sequences_to_test.append(
                                        [gene_var, sp_var, sequence_stop_codon_mutated, original_final_seq, tag_stop,
                                         detailed_tag_stop, start_in_frame_extended_fixed_length,
                                         stop_in_frame_extended_fixed_length, aligned_stop_index, structure_dm6,
                                         start_of_structure_relative_to_extended_window,
                                         stop_of_structure_relative_to_extended_window, windows_list[0],
                                         aligned_stop_index])
                                    selected_species.append(">" + sp_var)
                                    stop_codon_mutation.append(gene_var)

                                    if replace_native_stop == True:
                                        if sp_var == "dm6":
                                            # change native stop codon to another stops codons

                                            native_stop_codon = sequence_stop_codon_mutated[
                                                                aligned_stop_index:aligned_stop_index + 3]

                                            other_stop_codons = [stop for stop in stop_codons if
                                                                 stop != native_stop_codon]

                                            for stop in other_stop_codons:
                                                new_stop_sequence = replace_native_stop_codon(
                                                    sequence_stop_codon_mutated,
                                                    aligned_stop_index,
                                                    stop)
                                                final_sequences_to_test.append(
                                                    [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                     tag_stop + "/" + "alternative stop" + stop, detailed_tag_stop,
                                                     start_in_frame_extended_fixed_length,
                                                     stop_in_frame_extended_fixed_length,
                                                     aligned_stop_index, structure_dm6,
                                                     start_of_structure_relative_to_extended_window,
                                                     stop_of_structure_relative_to_extended_window, windows_list[0],
                                                     aligned_stop_index])
                                else:
                                    sequence_stop_codon_mutated_rest_site_mutated, tag_rest, detailed_tag_rest = mutate_restriction_site(
                                    sequence_stop_codon_mutated, site_replacements)
                                    tag = tag_stop + "/" + tag_rest
                                    detailed_tag = detailed_tag_stop + "/" + detailed_tag_rest
                                    final_check_on_stop_codons(sequence_stop_codon_mutated_rest_site_mutated, stop_codons)


                                    final_sequences_to_test.append(
                                        [gene_var, sp_var, sequence_stop_codon_mutated_rest_site_mutated,
                                         original_final_seq, tag, detailed_tag, start_in_frame_extended_fixed_length,
                                         stop_in_frame_extended_fixed_length, aligned_stop_index, structure_dm6,
                                         start_of_structure_relative_to_extended_window,
                                         stop_of_structure_relative_to_extended_window, windows_list[0],
                                         aligned_stop_index])
                                    selected_species.append(">" + sp_var)

                                    if replace_native_stop == True:
                                        if sp_var == "dm6":
                                            # change native stop codon to another stops codons

                                            native_stop_codon = sequence_stop_codon_mutated_rest_site_mutated[
                                                                aligned_stop_index:aligned_stop_index + 3]

                                            other_stop_codons = [stop for stop in stop_codons if
                                                                 stop != native_stop_codon]

                                            for stop in other_stop_codons:
                                                new_stop_sequence = replace_native_stop_codon(
                                                    sequence_stop_codon_mutated_rest_site_mutated,
                                                    aligned_stop_index,
                                                    stop)
                                                final_sequences_to_test.append(
                                                    [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                     tag + "/" + "alternative stop" + stop, detailed_tag,
                                                     start_in_frame_extended_fixed_length,
                                                     stop_in_frame_extended_fixed_length,
                                                     aligned_stop_index, structure_dm6,
                                                     start_of_structure_relative_to_extended_window,
                                                     stop_of_structure_relative_to_extended_window, windows_list[0],
                                                     aligned_stop_index])

                                    stop_codon_mutation.append(gene_var)
                                    restriction_site_mutation.append(gene_var)

                        elif len(stop_codon_indexes) == 0:
                            if region_type == "CDS_UTR":
                                excluded_species.append(">" + sp_var)
                                raise TypeError("no stop in other drosophilas")
                else:
                    excluded_species.append(">" + sp_var)








    df = pd.DataFrame(final_sequences_to_test, columns=["gene_id", "specie", "seq", "original_seq", "tag", "detailed_tag", "start", "end", "stop_index_in_seq", "dm6_structure",
                                                        "start_predicted_structure_in_seq", "stop_predicted_structure_in_seq", "window_num", "distance_from_stop"])

    #assert that there are no duplicates
    assert len(df) == len(set(df["seq"])), "There are duplicates in the sequences"
    #df = df.drop_duplicates(["gene_id", "specie", "seq", "original_seq", "tag", "detailed_tag"])


    # Count occurrences of each gene_id
    gene_counts = df["gene_id"].value_counts()

    # Create a new column 'gene_occurrence' based on 'gene_id'
    df["gene_occurrence"] = df["gene_id"].map(gene_counts)




    # Write the DataFrame to a CSV file




    #final check on stop codons

    for i in range(0, len(final_sequences_to_test)):
        sequence = final_sequences_to_test[i][2]
        final_check_on_stop_codons(sequence, stop_codons)

    exclude_sequences = []
    #final check on restriction sites

    restriction_sites = ["GATATC", "GCGGCCGC"]
    for i in range(0, len(final_sequences_to_test)):
        sequence = final_sequences_to_test[i][2]
        for restriction_site_var in restriction_sites:
            if restriction_site_var in sequence:
                print("Sequence", i, "has a restriction site:", restriction_site_var)
                exclude_sequences.append(final_sequences_to_test[i][2])

            else:
                #print("Sequence", i, "does not contain a restriction site:", restriction_site_var)
                continue


    #final check on 129nt length

    for i in range(0, len(final_sequences_to_test)):
        sequence = final_sequences_to_test[i][2]
        if len(sequence) != 129:
            print("Sequence", i, "does not have 129nt")
            exclude_sequences.append(final_sequences_to_test[i][2])

    print("these sequences has restriction sites even after mutation " + str(len(exclude_sequences)))
    print("I will exclude them")
    df = df[~df["seq"].isin(exclude_sequences)]

    print("number of genes after parsing:", len(set(df["gene_id"])))
    print("number of sequences after parsing:", len(df["gene_id"]))

    print("Number of genes with multiple stops:", len(set(multiple_stops)))
    print("Number of seq with multiple stops:", len(multiple_stops))

    print("Number of genes with restriction site mutation:", len(set(restriction_site_mutation)))
    print("Number of seq with restriction site mutation:", len(restriction_site_mutation))

    print("Number of genes with no mutation:", len(set(no_mutation)))
    print("Number of seq with no mutation:", len(no_mutation))

    print("Number of genes with stop codon mutation:", len(set(stop_codon_mutation)))
    print("Number of seq with stop codon mutation:", len(stop_codon_mutation))

    #remove sequences from exclude_sequences
    return df

def create_library_CDS_UTR(coordinates_of_selected_structure, region_type, replace_native_stop):
    # List of species
    sp_list = []

    # List to store final sequences to test
    final_sequences_to_test = []


    site_replacements = {"GATATC": "GAAATC", "GCGGCCGC": "GCAGCCGC"}
    restriction_sites = ["GATATC", "GCGGCCGC"]

    # List of restriction sites



    multiple_stops = []
    restriction_site_mutation = []
    no_mutation = []
    stop_codon_mutation = []
    stop_codons = ["TAA", "TAG", "TGA"]

    stop_num = 0

    included_sequences = []
    # Iterate over each gene in the list of selected windows
    for gene_clu_var in coordinates_of_selected_structure["gene_id_cluster_id"].tolist(): # for gene_clu_var  in gene_id_and_cluster

        gene_var = gene_clu_var.split("_")[0]

        #if gene_var == "FBgn0000504" and stop_num == 0:
        #   stop_num = 1
        #elif gene_var != "FBgn0000504" and stop_num == 0:
        #   continue
        #else:
        #   break


        ###########################work with dm6 seq############################################
        # Get the selected window for the current gene
        if_window_in_selected = coordinates_of_selected_structure[(coordinates_of_selected_structure.gene_id_cluster_id == gene_clu_var)]
        # Get the list of windows for the current gene
        windows_list = if_window_in_selected.locus_id.tolist()
        windows_list = list(map(lambda x: str(x).replace("window", ""), windows_list))
        windows_list = [int(x) for x in windows_list] #here i have one window per gene or one str per gene
        #assert that there is only onw window in the list
        assert len(windows_list) == 1, "There is more than one window for the gene"



        # Try to create an alignment from the fasta file
        try:
            transcript_ali = Alignment(
                open(
                    "from_maf_to_fasta/"
                    + gene_var
                    + ".fasta"
                ),
                fileformat="fasta",
            )

        # If the file is not found, try to create an alignment from the reverse fasta file
        except FileNotFoundError:
            transcript_ali = Alignment(
                open(
                    "from_maf_to_fasta/"
                    + gene_var
                    + ".rev.fasta"
                ),
                fileformat="fasta",
            )

        # Iterate over each sequence in the alignment
        for seq_var_name, seq_var_sequence in transcript_ali:
            # If the sequence name is "dm6"
            if seq_var_name == "dm6":
                # Convert the sequence to upper case and remove gaps
                dm6_seq = seq_var_sequence.upper()
                dm6_seq_without_gaps = dm6_seq.replace("-", "")

        # Get the PyRanges object for the current gene
        window_coord = str_CDS_pr[str_CDS_pr.gene_id_cluster_id == gene_clu_var ].df
        print(window_coord)

        # Correct the coordinates to have output in sequence as in file gene_ID.rnaz
        raw_sequence_of_window = dm6_seq_without_gaps[
            window_coord["Start"].iloc[0] - 1 :window_coord["End"].iloc[0] - 2
        ]

        length_of_window = len(raw_sequence_of_window)
        print("raw window length:")
        print(length_of_window)

        print("raw window sequence:")
        print(raw_sequence_of_window)

        # Do in frame extension

        five_prime_from_stop = (window_coord["End_CDS"].iloc[0] - 3) - (
            window_coord["Start"].iloc[0] - 1
        )

        print("five_prime_from_stop:")
        print(five_prime_from_stop)

        if five_prime_from_stop % 3 != 0:
            extension = 3 - five_prime_from_stop % 3
            start_in_frame_extended = window_coord["Start"].iloc[0] - 1 - extension
        else:
            start_in_frame_extended = window_coord["Start"].iloc[0] - 1


        three_prime_from_stop = (window_coord["End"].iloc[0] - 2) - (
            window_coord["End_CDS"].iloc[0]
        )

        print("three_prime_from_stop:")
        print(three_prime_from_stop)

        if three_prime_from_stop % 3 != 0:
            extension = three_prime_from_stop % 3
            stop_in_frame_extended = window_coord["End"].iloc[0] - 2 + 3 - extension
        else:
            stop_in_frame_extended = window_coord["End"].iloc[0] - 2

        sequence_of_window_in_frame = dm6_seq_without_gaps[
            start_in_frame_extended:stop_in_frame_extended
        ]

        print("in-frame window sequence:")
        print(sequence_of_window_in_frame)

        print("in-frame window length:")
        print(len(sequence_of_window_in_frame))

        if stop_in_frame_extended < len(dm6_seq_without_gaps):

            (start_in_frame_extended_fixed_length, stop_in_frame_extended_fixed_length,) = extension_up_to_certain_length(
                dm6_seq_without_gaps, start_in_frame_extended, stop_in_frame_extended, 129, region_type
            )

            #check if it is not none

            if start_in_frame_extended_fixed_length is None:
                #move to another gene
                continue

            sequence_of_window_in_frame_fixed_length = dm6_seq_without_gaps[
                start_in_frame_extended_fixed_length:stop_in_frame_extended_fixed_length
            ]

            print("in-frame window sequence with correct length:")
            print(sequence_of_window_in_frame_fixed_length)

            print("in-frame window length with correct length:")
            print(len(sequence_of_window_in_frame_fixed_length))

            delta_before_stop = (
                    window_coord["End_CDS"].iloc[0] - 3 - start_in_frame_extended_fixed_length
            )
            delta_after_stop = stop_in_frame_extended_fixed_length - (window_coord["End_CDS"].iloc[0])

            print(
                "before stop length: ",
                delta_before_stop,
            )
            print(
                "after stop length: ",
                delta_after_stop,
            )

            length_before_removing_stops = len(sequence_of_window_in_frame_fixed_length)

            print("length before removing stops: ", length_before_removing_stops)


            #i want to knwo where in sequence_of_window_in_frame_fixed_length is the start and the stop of structure

            start_of_structure_relative_to_transcript = window_coord["Start"].iloc[0] - 1
            stop_of_structure_relative_to_transcript = window_coord["End"].iloc[0] - 2

            start_of_structure_relative_to_extended_window = start_of_structure_relative_to_transcript - start_in_frame_extended_fixed_length
            stop_of_structure_relative_to_extended_window = stop_of_structure_relative_to_transcript - start_in_frame_extended_fixed_length

            print(sequence_of_window_in_frame_fixed_length[start_of_structure_relative_to_extended_window:stop_of_structure_relative_to_extended_window])
            print(raw_sequence_of_window )
            assert raw_sequence_of_window  == sequence_of_window_in_frame_fixed_length[start_of_structure_relative_to_extended_window:stop_of_structure_relative_to_extended_window], "The sequence of the structure is not the same as in the raw sequence of the window"

            print("start of structure relative to transcript: ", start_of_structure_relative_to_transcript)
            print("stop of structure relative to transcript: ", stop_of_structure_relative_to_transcript)
            print("start of structure relative to extended window: ", start_of_structure_relative_to_extended_window)
            print("stop of structure relative to extended window: ", stop_of_structure_relative_to_extended_window)

            print("sequence of the structure in the extended window:")
            print(sequence_of_window_in_frame_fixed_length[start_of_structure_relative_to_extended_window:stop_of_structure_relative_to_extended_window])



            # Count how many stops are in the final version of the structure and check if there is a second stop

            stop_codon_indexes = find_stop_codon_indexes(sequence_of_window_in_frame_fixed_length)
            print("indexes of stops: " + str(stop_codon_indexes))





            ###########################work with species############################################

            # Define the input file path
            input_file = (
                "RNAz_output_all_genes_maf_fasta_maf_rep1/"
                + gene_var
                + ".rnaz"
            )

            # Open the input file and read the data
            with open(input_file, "r") as file:
                data = file.read()

            # Split the data into records
            records = data.split(
                "############################  RNAz 2.1.1  ##############################"
            )

            # Iterate over each record
            for i, record in enumerate(records):
                # If the record index is in the list of windows
                if i in windows_list:
                    print("window number: " + str(i))
                    print(str(windows_list))
                    # If the record is not empty
                    if record.strip():
                        # Process the record to get the sequence and structure dictionaries
                        sequence_dic, structure_dic = process_record(record)

                        # Create an alignment from the sequence dictionary
                        ali_seq = Alignment(list(sequence_dic.items())[:-1])
                        print(ali_seq)

                        #compare raw sequence of window with the sequence from the ali_seq for dm6 and change U to T


                        if raw_sequence_of_window != ali_seq.get_seq(">dm6").replace("U", "T").replace("-", ""):
                            print("dm6 sequence from alignment is different from the raw sequence of the window")
                            print("dm6 sequence from alignment")
                            print(ali_seq.get_seq(">dm6"))
                            print("raw sequence of the window")
                            print(raw_sequence_of_window)
                            raise NameError("dm6 sequence from alignment is different from the raw sequence of the window")

                        # Create an alignment from the structure dictionary
                        ali_str = Alignment(list(structure_dic.items())[:-1])

                        structure_dm6 = ali_str.get_seq(">dm6").replace("-", "")
                        print(ali_str)





            n = 0

            stop_codons = ["TAA", "TAG", "TGA"]

            if region_type == "CDS" or region_type == "UTR":

                selected_species = [">dm6"]
                excluded_species = []

                sorted_df_identity_score = calc_score_identity(ali_str, ali_seq, list(set(selected_species)), [])
                species_to_test, too_similar_species = remove_species_with_too_similar_sequence(sorted_df_identity_score)
                excluded_species = excluded_species + too_similar_species

                ####visualize species ali before any manipulations

                sp_list = ["dm6"] + species_to_test

                print("here is the order of the species ", sp_list)



                position_in_ali_stop_codon_start = transcript_ali.position_in_ali(
                    "dm6", window_coord["End_CDS"].iloc[0] - 3
                )
                position_in_ali_stop_codon_stop = transcript_ali.position_in_ali(
                    "dm6", window_coord["End_CDS"].iloc[0]
                )

                print(
                    transcript_ali[
                    sp_list, position_in_ali_stop_codon_start:position_in_ali_stop_codon_stop,
                    ]
                )


                stop_of_structure_relative_to_transcript = window_coord["End"].iloc[0] - 2


                try:
                    position_in_ali_raw_structure_end = transcript_ali.position_in_ali(
                "dm6", stop_of_structure_relative_to_transcript
            )
                except IndexError:
                    print("end of structure is out of alignment")
                    continue



                shift_to_right = stop_in_frame_extended_fixed_length - stop_of_structure_relative_to_transcript
                shift_to_left = stop_of_structure_relative_to_transcript - start_in_frame_extended_fixed_length

                while len(set(selected_species)) != 3 and (
                        len(set(selected_species)) + len(set(excluded_species))) != ali_str.n_seqs():  # n <= 4:
                    n += 1
                    print("iteration " + str(n))

                    sorted_df_identity_score = calc_score_identity(ali_str, ali_seq, list(set(selected_species)),
                                                                   list(set(excluded_species)))
                    if n == 1:

                        sp_var = "dm6"
                        print("iteration " + str(n))
                        print("analysing " + sp_var + " specie")


                    else:
                        species_to_test = [e[1:] for e in sorted_df_identity_score["specie"].tolist()]
                        print(species_to_test)
                        sp_var = species_to_test[0]
                        print("iteration " + str(n))
                        print("analysing " + sp_var + " specie")



                    temp_sp_position_in_seq_stop = transcript_ali.position_in_seq(
                        sp_var, position_in_ali_raw_structure_end
                    )

                    #check if there is a gap; if yes include species in excluded_species

                    anchor_position_per_specie_seq = (
                        transcript_ali[
                        :, position_in_ali_raw_structure_end:position_in_ali_raw_structure_end + 1
                        ]
                        .get_seq(sp_var)
                        .upper()
                    )
                    print(anchor_position_per_specie_seq)


                    if anchor_position_per_specie_seq in ["A","T","G", "C"]:

                        print(" position of end of the structure relative to" + sp_var + " sequence " + str(temp_sp_position_in_seq_stop))
                        # Calculate the extended stop position
                        temp_sp_str_stop_extended = (
                                temp_sp_position_in_seq_stop + shift_to_right
                        )
                        print(" position of extended stop relative to" + sp_var + " sequence " + str(
                            temp_sp_str_stop_extended))
                        # Calculate the extended start position
                        temp_sp_str_start_extended = (
                                temp_sp_position_in_seq_stop - shift_to_left
                        )
                        print(" position of extended start relative to" + sp_var + "sequence " + str(
                            temp_sp_str_start_extended))
                        # Get the sequence and remove gaps
                        sequence = transcript_ali.get_seq(sp_var).upper()
                        sequence_without_gaps = sequence.replace("-", "")

                        # Get the final sequence from the sequence without gaps
                        final_seq = sequence_without_gaps[
                                    temp_sp_str_start_extended:temp_sp_str_stop_extended
                                    ]
                        original_final_seq = final_seq

                        print("final sequence of structure from " + sp_var + ": " + final_seq)
                        # Find the stop codon indexes in the final sequence
                        stop_codon_indexes = find_stop_codon_indexes(final_seq)  # rename

                        print("indexes of stops: " + str(stop_codon_indexes))
                        # Get the length of the final sequence before removing stops
                        length_before_removing_stops = len(final_seq)
                        print("how many stops in structure: " + str(len(stop_codon_indexes)))
                        # If there is more than one stop codon in the final sequence



                        if len(final_seq) % 3 != 0:
                            print(sp_var)
                            warnings.warn(
                                "structure for another specie is not in frame. i will change specie"
                            )
                            excluded_species.append(">" + sp_var)
                        elif len(final_seq) != 129:
                            print(sp_var)
                            warnings.warn(
                                "structure for another specie is not in frame. i will change specie"
                                )
                            excluded_species.append(">" + sp_var)
                        else:
                            stop_codon_per_specie = check_Stop_codon_in_alignment(transcript_ali,
                                                                                  position_in_ali_stop_codon_start,
                                                                                  position_in_ali_stop_codon_stop, sp_var)




                            if stop_codon_per_specie in stop_codons:
                                if len(stop_codon_indexes) > 0: ###i will mutate all stops


                                    print("more than one stop in other drosophilas")
                                    multiple_stops.append(gene_var)


                                    aligned_stop_index = delta_before_stop

                                    mutation_patterns = [{"TAA": "TTA", "TAG": "TAT", "TGA": "TTA"},
                                                            {"TAA": "TAT", "TAG": "TGG", "TGA": "TGG"}]

                                    native_stop_codon_context, tag_context, detailed_tag_context = get_native_stop_context(transcript_ali,
                                                                                        position_in_ali_stop_codon_start,
                                                                                        sp_var)

                                    for mutation_pattern in mutation_patterns:

                                        final_seq_stop_codon_mutated, tag_stop, detailed_tag_stop = replace_stop_codon(
                                            final_seq,
                                            mutation_pattern,
                                            aligned_stop_index)

                                        if region_type == "CDS":
                                            if 129 - stop_of_structure_relative_to_extended_window >= 15:
                                                #remove last 15 nt and put native stop codon context after
                                                comment = "last 15 nt were replaced/" + final_seq_stop_codon_mutated[-15:] + "_to_" + native_stop_codon_context
                                                final_seq_stop_codon_mutated = final_seq_stop_codon_mutated[:-15] + native_stop_codon_context
                                                current_stop_codon = find_stop_codon_indexes(final_seq_stop_codon_mutated)[0]


                                            else:
                                                #caluclate what is the distance from the atop codon


                                                #remove first 15 nt and put native stop codon context after
                                                comment = "first 15 nt were replaced/" + final_seq_stop_codon_mutated[:15] + "_to_" + native_stop_codon_context
                                                final_seq_stop_codon_mutated =  final_seq_stop_codon_mutated[15:] + native_stop_codon_context
                                                current_stop_codon = find_stop_codon_indexes(final_seq_stop_codon_mutated)[0]


                                        elif region_type == "UTR":

                                            if start_of_structure_relative_to_extended_window >= 15:
                                                #remove last 15 nt and put native stop codon context BEFORE
                                                comment = "first 15 nt were replaced/" + final_seq_stop_codon_mutated[:15] + "_to_" + native_stop_codon_context
                                                final_seq_stop_codon_mutated = native_stop_codon_context + final_seq_stop_codon_mutated[15:]
                                                current_stop_codon = find_stop_codon_indexes(final_seq_stop_codon_mutated)[0]


                                            else:
                                                #remove first 15 nt and put native stop codon context BEFORE
                                                comment = "last 15 nt were replaced/" + final_seq_stop_codon_mutated[-15:] + "_to_" + native_stop_codon_context
                                                final_seq_stop_codon_mutated = native_stop_codon_context + final_seq_stop_codon_mutated[:-15]
                                                current_stop_codon = find_stop_codon_indexes(final_seq_stop_codon_mutated)[0]





                                        if all(site not in final_seq_stop_codon_mutated for site in site_replacements):
                                            print("no restriction sites")
                                            final_check_on_stop_codons(final_seq_stop_codon_mutated, stop_codons)

                                            if final_seq_stop_codon_mutated not in included_sequences:
                                                final_sequences_to_test.append(
                                                    [gene_var, sp_var, final_seq_stop_codon_mutated, original_final_seq,
                                                     tag_stop + "/" + tag_context,
                                                     detailed_tag_stop +  "/" + detailed_tag_context, start_in_frame_extended_fixed_length,
                                                     stop_in_frame_extended_fixed_length, current_stop_codon, structure_dm6,
                                                     start_of_structure_relative_to_extended_window,
                                                     stop_of_structure_relative_to_extended_window, windows_list[0], aligned_stop_index, comment])

                                                selected_species.append(">" + sp_var)
                                                stop_codon_mutation.append(gene_var)
                                                included_sequences.append(final_seq_stop_codon_mutated)


                                            if replace_native_stop == True:
                                                if sp_var == "dm6":
                                                    # change native stop codon to another stops codons

                                                    native_stop_codon = final_seq_stop_codon_mutated[
                                                                        current_stop_codon:current_stop_codon + 3]

                                                    other_stop_codons = [stop for stop in stop_codons if
                                                                         stop != native_stop_codon]

                                                    for stop in other_stop_codons:
                                                        new_stop_sequence = replace_native_stop_codon(
                                                            final_seq_stop_codon_mutated,
                                                            current_stop_codon,
                                                            stop)

                                                        if new_stop_sequence not in included_sequences:

                                                            final_sequences_to_test.append([gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                             tag_stop + "/" + tag_context + "/" + "alternative stop" + stop,
                                                             detailed_tag_stop +  "/" + detailed_tag_context, start_in_frame_extended_fixed_length,
                                                             stop_in_frame_extended_fixed_length, current_stop_codon,
                                                             structure_dm6,
                                                             start_of_structure_relative_to_extended_window,
                                                             stop_of_structure_relative_to_extended_window, windows_list[0],
                                                             aligned_stop_index, comment])

                                                            included_sequences.append(new_stop_sequence)



                                        else:
                                            print("mutation of restriction sites")
                                            final_seq_stop_codon_mutated_rest_site_mutated, tag_rest, detailed_tag_rest = mutate_restriction_site(
                                                final_seq_stop_codon_mutated,
                                                site_replacements)
                                            tag = tag_stop + "/" + tag_rest
                                            detailed_tag = detailed_tag_stop + "/" + detailed_tag_rest



                                            final_check_on_stop_codons(final_seq_stop_codon_mutated_rest_site_mutated,
                                                                       stop_codons)

                                            if final_seq_stop_codon_mutated_rest_site_mutated not in included_sequences:
                                                final_sequences_to_test.append(
                                                    [gene_var, sp_var, final_seq_stop_codon_mutated_rest_site_mutated,
                                                     original_final_seq, tag + "/" + tag_context, detailed_tag + "/" + detailed_tag_context,
                                                     start_in_frame_extended_fixed_length,
                                                     stop_in_frame_extended_fixed_length, current_stop_codon, structure_dm6,
                                                     start_of_structure_relative_to_extended_window,
                                                     stop_of_structure_relative_to_extended_window, windows_list[0], aligned_stop_index, comment])

                                                selected_species.append(">" + sp_var)
                                                stop_codon_mutation.append(gene_var)
                                                restriction_site_mutation.append(gene_var)
                                                included_sequences.append(final_seq_stop_codon_mutated_rest_site_mutated)

                                            if replace_native_stop == True:
                                                if sp_var == "dm6":
                                                    # change native stop codon to another stops codons

                                                    native_stop_codon = final_seq_stop_codon_mutated_rest_site_mutated[
                                                                        current_stop_codon:current_stop_codon + 3]

                                                    other_stop_codons = [stop for stop in stop_codons if
                                                                         stop != native_stop_codon]

                                                    for stop in other_stop_codons:
                                                        new_stop_sequence = replace_native_stop_codon(
                                                            final_seq_stop_codon_mutated_rest_site_mutated,
                                                            current_stop_codon,
                                                            stop)

                                                        final_check_on_stop_codons(new_stop_sequence, stop_codons)

                                                        if new_stop_sequence not in included_sequences:

                                                            final_sequences_to_test.append([gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                             tag + "/" + tag_context + "/" + "alternative stop" + stop,
                                                             detailed_tag + "/" + detailed_tag_context, start_in_frame_extended_fixed_length,
                                                             stop_in_frame_extended_fixed_length, current_stop_codon,
                                                             structure_dm6,
                                                             start_of_structure_relative_to_extended_window,
                                                             stop_of_structure_relative_to_extended_window, windows_list[0],
                                                             aligned_stop_index, comment])

                                                            included_sequences.append(new_stop_sequence)


                                elif len(stop_codon_indexes) == 0:
                                    aligned_stop_index = delta_before_stop

                                    native_stop_codon_context, tag_context, detailed_tag_context = get_native_stop_context(transcript_ali,
                                                                                        position_in_ali_stop_codon_start,

                                                                                        sp_var)

                                    if region_type == "CDS":
                                        if 129 - stop_of_structure_relative_to_extended_window >= 15:
                                            # remove last 15 nt and put native stop codon context after
                                            comment = "last 15 nt were replaced/" + final_seq[-15:] + "_to_" + native_stop_codon_context
                                            final_seq = final_seq[:-15] + native_stop_codon_context
                                            current_stop_codon = find_stop_codon_indexes(final_seq)[0]


                                        else:
                                            # remove first 15 nt and put native stop codon context after
                                            comment = "first 15 nt were replaced/" + final_seq[:15] + "_to_" + native_stop_codon_context
                                            final_seq = final_seq[15:] + native_stop_codon_context
                                            current_stop_codon = find_stop_codon_indexes(final_seq)[0]


                                    elif region_type == "UTR":

                                        if start_of_structure_relative_to_extended_window >= 15:
                                            # remove last 15 nt and put native stop codon context BEFORE
                                            comment = "first 15 nt were replaced/" + final_seq[:15] + "_to_" + native_stop_codon_context
                                            final_seq = native_stop_codon_context + final_seq[15:]
                                            current_stop_codon = find_stop_codon_indexes(final_seq)[0]


                                        else:
                                            # remove first 15 nt and put native stop codon context BEFORE
                                            comment = "last 15 nt were replaced/" + final_seq[-15:] + "_to_" + native_stop_codon_context
                                            final_seq = native_stop_codon_context + final_seq[:-15]
                                            current_stop_codon = find_stop_codon_indexes(final_seq)[0]



                                    if all(site not in final_seq for site in site_replacements):
                                        print("no restriction sites")
                                        final_check_on_stop_codons(final_seq, stop_codons)
                                        if final_seq not in included_sequences:

                                            final_sequences_to_test.append(
                                                [gene_var, sp_var, final_seq, original_final_seq, "no mutation" + "/" + tag_context, "" + "/" + detailed_tag_context,
                                                 start_in_frame_extended_fixed_length,
                                                 stop_in_frame_extended_fixed_length,
                                                 current_stop_codon, structure_dm6,
                                                 start_of_structure_relative_to_extended_window,
                                                 stop_of_structure_relative_to_extended_window,windows_list[0],aligned_stop_index, comment])
                                            selected_species.append(">" + sp_var)
                                            no_mutation.append(gene_var)
                                            included_sequences.append(final_seq)

                                        if replace_native_stop == True:
                                            if sp_var == "dm6":
                                                # change native stop codon to another stops codons

                                                native_stop_codon = final_seq[
                                                                    current_stop_codon:current_stop_codon + 3]

                                                other_stop_codons = [stop for stop in stop_codons if
                                                                     stop != native_stop_codon]

                                                for stop in other_stop_codons:
                                                    new_stop_sequence = replace_native_stop_codon(
                                                        final_seq,
                                                        current_stop_codon,
                                                        stop)

                                                    if new_stop_sequence not in included_sequences:

                                                        final_sequences_to_test.append(
                                                            [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                             "no mutation" + "/" + tag_context + "/" +"alternative stop" + stop,
                                                             "" + "/" + detailed_tag_context, start_in_frame_extended_fixed_length,
                                                             stop_in_frame_extended_fixed_length, current_stop_codon,
                                                             structure_dm6,
                                                             start_of_structure_relative_to_extended_window,
                                                             stop_of_structure_relative_to_extended_window, windows_list[0],
                                                             aligned_stop_index, comment])

                                                        included_sequences.append(new_stop_sequence)


                                    else:
                                        print("mutation of restriction sites")
                                        final_seq_mutated, tag, detailed_tag = mutate_restriction_site(
                                            final_seq,
                                            site_replacements)
                                        final_check_on_stop_codons(final_seq_mutated, stop_codons)

                                        if final_seq_mutated not in included_sequences:
                                            final_sequences_to_test.append(
                                                [gene_var, sp_var, final_seq_mutated, original_final_seq, tag + "/" + tag_context,
                                                 detailed_tag + "/" + detailed_tag_context,
                                                 start_in_frame_extended_fixed_length,
                                                 stop_in_frame_extended_fixed_length,
                                                 current_stop_codon, structure_dm6,
                                                 start_of_structure_relative_to_extended_window,
                                                 stop_of_structure_relative_to_extended_window, windows_list[0], aligned_stop_index, comment])
                                            selected_species.append(">" + sp_var)
                                            restriction_site_mutation.append(gene_var)
                                            included_sequences.append(final_seq_mutated)

                                        if replace_native_stop == True:
                                            if sp_var == "dm6":
                                                # change native stop codon to another stops codons

                                                native_stop_codon = final_seq_mutated[
                                                                    current_stop_codon:current_stop_codon + 3]

                                                other_stop_codons = [stop for stop in stop_codons if
                                                                     stop != native_stop_codon]

                                                for stop in other_stop_codons:
                                                    new_stop_sequence = replace_native_stop_codon(
                                                        final_seq_mutated,
                                                        current_stop_codon,
                                                        stop)

                                                    final_check_on_stop_codons(new_stop_sequence, stop_codons)

                                                    if new_stop_sequence not in included_sequences:

                                                        final_sequences_to_test.append(
                                                            [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                             tag + "/" + tag_context + "/" +" alternative stop" + stop,
                                                             detailed_tag + "/" + detailed_tag_context, start_in_frame_extended_fixed_length,
                                                             stop_in_frame_extended_fixed_length, current_stop_codon,
                                                             structure_dm6,
                                                             start_of_structure_relative_to_extended_window,
                                                             stop_of_structure_relative_to_extended_window, windows_list[0],
                                                             aligned_stop_index, comment])

                                                        included_sequences.append(new_stop_sequence)
                            else:
                                excluded_species.append(">" + sp_var)

                    else:
                        excluded_species.append(">" + sp_var)

        else:
            print("window is not in frame cause I can not extend it to be in frame. this is end of the transcript")
            continue











    df = pd.DataFrame(final_sequences_to_test, columns=["gene_id", "specie", "seq", "original_seq", "tag", "detailed_tag", "start", "end", "stop_index_in_seq", "dm6_structure",
                                                        "start_predicted_structure_in_seq", "stop_predicted_structure_in_seq", "window_num", "distance_from_stop", "comment"])

    #assert that there are no duplicates
    assert len(df) == len(set(df["seq"])), "There are duplicates in the final sequences to test"
    #df = df.drop_duplicates(["gene_id", "specie", "seq", "original_seq", "tag", "detailed_tag"])


    # Count occurrences of each gene_id
    gene_counts = df["gene_id"].value_counts()

    # Create a new column 'gene_occurrence' based on 'gene_id'
    df["gene_occurrence"] = df["gene_id"].map(gene_counts)


    # Write the DataFrame to a CSV file




    #final check on stop codons



    for i in range(0, len(final_sequences_to_test)):
        sequence = final_sequences_to_test[i][2]
        final_check_on_stop_codons(sequence, stop_codons)

    exclude_sequences = []
    #final check on restriction sites

    restriction_sites = ["GATATC", "GCGGCCGC"]
    for i in range(0, len(final_sequences_to_test)):
        sequence = final_sequences_to_test[i][2]
        for restriction_site_var in restriction_sites:
            if restriction_site_var in sequence:
                print("Sequence", i, "has a restriction site:", restriction_site_var)
                exclude_sequences.append(final_sequences_to_test[i][2])

            else:
                #print("Sequence", i, "does not contain a restriction site:", restriction_site_var)
                continue


    print("these sequences has restriction sites even after mutation " + str(len(exclude_sequences)))

    #final check on 129 nt length
    for i in range(0, len(final_sequences_to_test)):
        sequence = final_sequences_to_test[i][2]
        if len(sequence) != 129:
            print("Sequence", i, "does not have 129 nt")
            exclude_sequences.append(final_sequences_to_test[i][2])

        else:
            continue

    df = df[~df["seq"].isin(exclude_sequences)]

    print("number of genes after parsing:", len(set(df["gene_id"])))
    print("number of sequences after parsing:", len(df["gene_id"]))

    print("Number of genes with multiple stops:", len(set(multiple_stops)))
    print("Number of seq with multiple stops:", len(multiple_stops))

    print("Number of genes with restriction site mutation:", len(set(restriction_site_mutation)))
    print("Number of seq with restriction site mutation:", len(restriction_site_mutation))

    print("Number of genes with no mutation:", len(set(no_mutation)))
    print("Number of seq with no mutation:", len(no_mutation))

    print("Number of genes with stop codon mutation:", len(set(stop_codon_mutation)))
    print("Number of seq with stop codon mutation:", len(stop_codon_mutation))


    return df



def create_library_CDS_UTR(coordinates_of_selected_structure, region_type, replace_native_stop):
    # List of species
    sp_list = []

    # List to store final sequences to test
    final_sequences_to_test = []


    site_replacements = {"GATATC": "GAAATC", "GCGGCCGC": "GCAGCCGC"}
    restriction_sites = ["GATATC", "GCGGCCGC"]

    # List of restriction sites



    multiple_stops = []
    restriction_site_mutation = []
    no_mutation = []
    stop_codon_mutation = []
    stop_codons = ["TAA", "TAG", "TGA"]

    stop_num = 0

    included_sequences = []
    # Iterate over each gene in the list of selected windows
    for gene_clu_var in coordinates_of_selected_structure["gene_id_cluster_id"].tolist(): # for gene_clu_var  in gene_id_and_cluster

        gene_var = gene_clu_var.split("_")[0]

        if gene_var == "FBgn0039858" and stop_num == 0:
           stop_num = 1
        elif gene_var != "FBgn0039858" and stop_num == 0:
           continue
        else:
           break


        ###########################work with dm6 seq############################################
        # Get the selected window for the current gene
        if_window_in_selected = coordinates_of_selected_structure[(coordinates_of_selected_structure.gene_id_cluster_id == gene_clu_var)]
        # Get the list of windows for the current gene
        windows_list = if_window_in_selected.locus_id.tolist()
        windows_list = list(map(lambda x: str(x).replace("window", ""), windows_list))
        windows_list = [int(x) for x in windows_list] #here i have one window per gene or one str per gene
        #assert that there is only onw window in the list
        assert len(windows_list) == 1, "There is more than one window for the gene"



        # Try to create an alignment from the fasta file
        try:
            transcript_ali = Alignment(
                open(
                    "from_maf_to_fasta/"
                    + gene_var
                    + ".fasta"
                ),
                fileformat="fasta",
            )

        # If the file is not found, try to create an alignment from the reverse fasta file
        except FileNotFoundError:
            transcript_ali = Alignment(
                open(
                    "from_maf_to_fasta/"
                    + gene_var
                    + ".rev.fasta"
                ),
                fileformat="fasta",
            )

        # Iterate over each sequence in the alignment
        for seq_var_name, seq_var_sequence in transcript_ali:
            # If the sequence name is "dm6"
            if seq_var_name == "dm6":
                # Convert the sequence to upper case and remove gaps
                dm6_seq = seq_var_sequence.upper()
                dm6_seq_without_gaps = dm6_seq.replace("-", "")

        # Get the PyRanges object for the current gene
        window_coord = str_CDS_pr[str_CDS_pr.gene_id_cluster_id == gene_clu_var ].df
        print(window_coord)

        # Correct the coordinates to have output in sequence as in file gene_ID.rnaz
        raw_sequence_of_window = dm6_seq_without_gaps[
            window_coord["Start"].iloc[0] - 1 :window_coord["End"].iloc[0] - 2
        ]

        length_of_window = len(raw_sequence_of_window)
        print("raw window length:")
        print(length_of_window)

        print("raw window sequence:")
        print(raw_sequence_of_window)

        # Do in frame extension

        five_prime_from_stop = (window_coord["End_CDS"].iloc[0] - 3) - (
            window_coord["Start"].iloc[0] - 1
        )

        print("five_prime_from_stop:")
        print(five_prime_from_stop)

        if five_prime_from_stop % 3 != 0:
            extension = 3 - five_prime_from_stop % 3
            start_in_frame_extended = window_coord["Start"].iloc[0] - 1 - extension
        else:
            start_in_frame_extended = window_coord["Start"].iloc[0] - 1


        three_prime_from_stop = (window_coord["End"].iloc[0] - 2) - (
            window_coord["End_CDS"].iloc[0]
        )

        print("three_prime_from_stop:")
        print(three_prime_from_stop)

        if three_prime_from_stop % 3 != 0:
            extension = three_prime_from_stop % 3
            stop_in_frame_extended = window_coord["End"].iloc[0] - 2 + 3 - extension
        else:
            stop_in_frame_extended = window_coord["End"].iloc[0] - 2

        sequence_of_window_in_frame = dm6_seq_without_gaps[
            start_in_frame_extended:stop_in_frame_extended
        ]

        print("in-frame window sequence:")
        print(sequence_of_window_in_frame)

        print("in-frame window length:")
        print(len(sequence_of_window_in_frame))

        if stop_in_frame_extended < len(dm6_seq_without_gaps):

            (start_in_frame_extended_fixed_length, stop_in_frame_extended_fixed_length,) = extension_up_to_certain_length(
                dm6_seq_without_gaps, start_in_frame_extended, stop_in_frame_extended, 129, region_type
            )

            #check if it is not none

            if start_in_frame_extended_fixed_length is None:
                #move to another gene
                continue

            sequence_of_window_in_frame_fixed_length = dm6_seq_without_gaps[
                start_in_frame_extended_fixed_length:stop_in_frame_extended_fixed_length
            ]

            print("in-frame window sequence with correct length:")
            print(sequence_of_window_in_frame_fixed_length)

            print("in-frame window length with correct length:")
            print(len(sequence_of_window_in_frame_fixed_length))

            delta_before_stop = (
                    window_coord["End_CDS"].iloc[0] - 3 - start_in_frame_extended_fixed_length
            )
            delta_after_stop = stop_in_frame_extended_fixed_length - (window_coord["End_CDS"].iloc[0])

            print(
                "before stop length: ",
                delta_before_stop,
            )
            print(
                "after stop length: ",
                delta_after_stop,
            )

            length_before_removing_stops = len(sequence_of_window_in_frame_fixed_length)

            print("length before removing stops: ", length_before_removing_stops)


            #i want to knwo where in sequence_of_window_in_frame_fixed_length is the start and the stop of structure

            start_of_structure_relative_to_transcript = window_coord["Start"].iloc[0] - 1
            stop_of_structure_relative_to_transcript = window_coord["End"].iloc[0] - 2

            start_of_structure_relative_to_extended_window = start_of_structure_relative_to_transcript - start_in_frame_extended_fixed_length
            stop_of_structure_relative_to_extended_window = stop_of_structure_relative_to_transcript - start_in_frame_extended_fixed_length

            print(sequence_of_window_in_frame_fixed_length[start_of_structure_relative_to_extended_window:stop_of_structure_relative_to_extended_window])
            print(raw_sequence_of_window )
            assert raw_sequence_of_window  == sequence_of_window_in_frame_fixed_length[start_of_structure_relative_to_extended_window:stop_of_structure_relative_to_extended_window], "The sequence of the structure is not the same as in the raw sequence of the window"

            print("start of structure relative to transcript: ", start_of_structure_relative_to_transcript)
            print("stop of structure relative to transcript: ", stop_of_structure_relative_to_transcript)
            print("start of structure relative to extended window: ", start_of_structure_relative_to_extended_window)
            print("stop of structure relative to extended window: ", stop_of_structure_relative_to_extended_window)

            print("sequence of the structure in the extended window:")
            print(sequence_of_window_in_frame_fixed_length[start_of_structure_relative_to_extended_window:stop_of_structure_relative_to_extended_window])



            # Count how many stops are in the final version of the structure and check if there is a second stop

            stop_codon_indexes = find_stop_codon_indexes(sequence_of_window_in_frame_fixed_length)
            print("indexes of stops: " + str(stop_codon_indexes))





            ###########################work with species############################################

            # Define the input file path
            input_file = (
                "RNAz_output_all_genes_maf_fasta_maf_rep1/"
                + gene_var
                + ".rnaz"
            )

            # Open the input file and read the data
            with open(input_file, "r") as file:
                data = file.read()

            # Split the data into records
            records = data.split(
                "############################  RNAz 2.1.1  ##############################"
            )

            # Iterate over each record
            for i, record in enumerate(records):
                # If the record index is in the list of windows
                if i in windows_list:
                    print("window number: " + str(i))
                    print(str(windows_list))
                    # If the record is not empty
                    if record.strip():
                        # Process the record to get the sequence and structure dictionaries
                        sequence_dic, structure_dic = process_record(record)

                        # Create an alignment from the sequence dictionary
                        ali_seq = Alignment(list(sequence_dic.items())[:-1])
                        print(ali_seq)

                        #compare raw sequence of window with the sequence from the ali_seq for dm6 and change U to T


                        if raw_sequence_of_window != ali_seq.get_seq(">dm6").replace("U", "T").replace("-", ""):
                            print("dm6 sequence from alignment is different from the raw sequence of the window")
                            print("dm6 sequence from alignment")
                            print(ali_seq.get_seq(">dm6"))
                            print("raw sequence of the window")
                            print(raw_sequence_of_window)
                            raise NameError("dm6 sequence from alignment is different from the raw sequence of the window")

                        # Create an alignment from the structure dictionary
                        ali_str = Alignment(list(structure_dic.items())[:-1])

                        structure_dm6 = ali_str.get_seq(">dm6").replace("-", "")
                        print(ali_str)





            n = 0

            stop_codons = ["TAA", "TAG", "TGA"]

            if region_type == "CDS" or region_type == "UTR":

                selected_species = [">dm6"]
                excluded_species = []

                sorted_df_identity_score = calc_score_identity(ali_str, ali_seq, list(set(selected_species)), [])
                species_to_test, too_similar_species = remove_species_with_too_similar_sequence(sorted_df_identity_score)
                excluded_species = excluded_species + too_similar_species

                ####visualize species ali before any manipulations

                sp_list = ["dm6"] + species_to_test

                print("here is the order of the species ", sp_list)



                position_in_ali_stop_codon_start = transcript_ali.position_in_ali(
                    "dm6", window_coord["End_CDS"].iloc[0] - 3
                )
                position_in_ali_stop_codon_stop = transcript_ali.position_in_ali(
                    "dm6", window_coord["End_CDS"].iloc[0]
                )

                print(
                    transcript_ali[
                    sp_list, position_in_ali_stop_codon_start:position_in_ali_stop_codon_stop,
                    ]
                )


                stop_of_structure_relative_to_transcript = window_coord["End"].iloc[0] - 2


                try:
                    position_in_ali_raw_structure_end = transcript_ali.position_in_ali(
                "dm6", stop_of_structure_relative_to_transcript
            )
                except IndexError:
                    print("end of structure is out of alignment")
                    continue



                shift_to_right = stop_in_frame_extended_fixed_length - stop_of_structure_relative_to_transcript
                shift_to_left = stop_of_structure_relative_to_transcript - start_in_frame_extended_fixed_length

                while len(set(selected_species)) != 3 and (
                        len(set(selected_species)) + len(set(excluded_species))) != ali_str.n_seqs():  # n <= 4:
                    n += 1
                    print("iteration " + str(n))

                    sorted_df_identity_score = calc_score_identity(ali_str, ali_seq, list(set(selected_species)),
                                                                   list(set(excluded_species)))
                    if n == 1:

                        sp_var = "dm6"
                        print("iteration " + str(n))
                        print("analysing " + sp_var + " specie")


                    else:
                        species_to_test = [e[1:] for e in sorted_df_identity_score["specie"].tolist()]
                        print(species_to_test)
                        sp_var = species_to_test[0]
                        print("iteration " + str(n))
                        print("analysing " + sp_var + " specie")



                    temp_sp_position_in_seq_stop = transcript_ali.position_in_seq(
                        sp_var, position_in_ali_raw_structure_end
                    )

                    #check if there is a gap; if yes include species in excluded_species

                    anchor_position_per_specie_seq = (
                        transcript_ali[
                        :, position_in_ali_raw_structure_end:position_in_ali_raw_structure_end + 1
                        ]
                        .get_seq(sp_var)
                        .upper()
                    )
                    print(anchor_position_per_specie_seq)


                    if anchor_position_per_specie_seq in ["A","T","G", "C"]:

                        print(" position of end of the structure relative to" + sp_var + " sequence " + str(temp_sp_position_in_seq_stop))
                        # Calculate the extended stop position
                        temp_sp_str_stop_extended = (
                                temp_sp_position_in_seq_stop + shift_to_right
                        )
                        print(" position of extended stop relative to" + sp_var + " sequence " + str(
                            temp_sp_str_stop_extended))
                        # Calculate the extended start position
                        temp_sp_str_start_extended = (
                                temp_sp_position_in_seq_stop - shift_to_left
                        )
                        print(" position of extended start relative to" + sp_var + "sequence " + str(
                            temp_sp_str_start_extended))
                        # Get the sequence and remove gaps
                        sequence = transcript_ali.get_seq(sp_var).upper()
                        sequence_without_gaps = sequence.replace("-", "")

                        # Get the final sequence from the sequence without gaps
                        final_seq = sequence_without_gaps[
                                    temp_sp_str_start_extended:temp_sp_str_stop_extended
                                    ]
                        original_final_seq = final_seq

                        print("final sequence of structure from " + sp_var + ": " + final_seq)
                        # Find the stop codon indexes in the final sequence
                        stop_codon_indexes = find_stop_codon_indexes(final_seq)  # rename

                        print("indexes of stops: " + str(stop_codon_indexes))
                        # Get the length of the final sequence before removing stops
                        length_before_removing_stops = len(final_seq)
                        print("how many stops in structure: " + str(len(stop_codon_indexes)))
                        # If there is more than one stop codon in the final sequence



                        if len(final_seq) % 3 != 0:
                            print(sp_var)
                            warnings.warn(
                                "structure for another specie is not in frame. i will change specie"
                            )
                            excluded_species.append(">" + sp_var)
                        elif len(final_seq) != 129:
                            print(sp_var)
                            warnings.warn(
                                "structure for another specie is not in frame. i will change specie"
                                )
                            excluded_species.append(">" + sp_var)
                        else:
                            stop_codon_per_specie = check_Stop_codon_in_alignment(transcript_ali,
                                                                                  position_in_ali_stop_codon_start,
                                                                                  position_in_ali_stop_codon_stop, sp_var)




                            if stop_codon_per_specie in stop_codons:
                                if len(stop_codon_indexes) > 0: ###i will mutate all stops


                                    print("more than one stop in other drosophilas")
                                    multiple_stops.append(gene_var)


                                    aligned_stop_index = delta_before_stop

                                    mutation_patterns = [{"TAA": "TTA", "TAG": "TAT", "TGA": "TTA"},
                                                            {"TAA": "TAT", "TAG": "TGG", "TGA": "TGG"}]

                                    native_stop_codon_context, tag_context, detailed_tag_context = get_native_stop_context(transcript_ali,
                                                                                        position_in_ali_stop_codon_start,
                                                                                        sp_var)

                                    for mutation_pattern in mutation_patterns:

                                        final_seq_stop_codon_mutated, tag_stop, detailed_tag_stop = replace_stop_codon(
                                            final_seq,
                                            mutation_pattern,
                                            aligned_stop_index)

                                        if region_type == "CDS":
                                            if 129 - stop_of_structure_relative_to_extended_window >= 15:
                                                #remove last 15 nt and put native stop codon context after
                                                comment = "last 15 nt were replaced/" + final_seq_stop_codon_mutated[-15:] + "_to_" + native_stop_codon_context
                                                final_seq_stop_codon_mutated = final_seq_stop_codon_mutated[:-15] + native_stop_codon_context
                                                current_stop_codon = find_stop_codon_indexes(final_seq_stop_codon_mutated)[0]


                                            else:
                                                #caluclate what is the distance from the atop codon


                                                #remove first 15 nt and put native stop codon context after
                                                comment = "first 15 nt were replaced/" + final_seq_stop_codon_mutated[:15] + "_to_" + native_stop_codon_context
                                                final_seq_stop_codon_mutated =  final_seq_stop_codon_mutated[15:] + native_stop_codon_context
                                                current_stop_codon = find_stop_codon_indexes(final_seq_stop_codon_mutated)[0]


                                        elif region_type == "UTR":

                                            if start_of_structure_relative_to_extended_window >= 15:
                                                #remove last 15 nt and put native stop codon context BEFORE
                                                comment = "first 15 nt were replaced/" + final_seq_stop_codon_mutated[:15] + "_to_" + native_stop_codon_context
                                                final_seq_stop_codon_mutated = native_stop_codon_context + final_seq_stop_codon_mutated[15:]
                                                current_stop_codon = find_stop_codon_indexes(final_seq_stop_codon_mutated)[0]


                                            else:
                                                #remove first 15 nt and put native stop codon context BEFORE
                                                comment = "last 15 nt were replaced/" + final_seq_stop_codon_mutated[-15:] + "_to_" + native_stop_codon_context
                                                final_seq_stop_codon_mutated = native_stop_codon_context + final_seq_stop_codon_mutated[:-15]
                                                current_stop_codon = find_stop_codon_indexes(final_seq_stop_codon_mutated)[0]





                                        if all(site not in final_seq_stop_codon_mutated for site in site_replacements):
                                            print("no restriction sites")
                                            final_check_on_stop_codons(final_seq_stop_codon_mutated, stop_codons)

                                            if final_seq_stop_codon_mutated not in included_sequences:
                                                final_sequences_to_test.append(
                                                    [gene_var, sp_var, final_seq_stop_codon_mutated, original_final_seq,
                                                     tag_stop + "/" + tag_context,
                                                     detailed_tag_stop +  "/" + detailed_tag_context, start_in_frame_extended_fixed_length,
                                                     stop_in_frame_extended_fixed_length, current_stop_codon, structure_dm6,
                                                     start_of_structure_relative_to_extended_window,
                                                     stop_of_structure_relative_to_extended_window, windows_list[0], aligned_stop_index, comment])

                                                selected_species.append(">" + sp_var)
                                                stop_codon_mutation.append(gene_var)
                                                included_sequences.append(final_seq_stop_codon_mutated)


                                            if replace_native_stop == True:
                                                if sp_var == "dm6":
                                                    # change native stop codon to another stops codons

                                                    native_stop_codon = final_seq_stop_codon_mutated[
                                                                        current_stop_codon:current_stop_codon + 3]

                                                    other_stop_codons = [stop for stop in stop_codons if
                                                                         stop != native_stop_codon]

                                                    for stop in other_stop_codons:
                                                        new_stop_sequence = replace_native_stop_codon(
                                                            final_seq_stop_codon_mutated,
                                                            current_stop_codon,
                                                            stop)

                                                        if new_stop_sequence not in included_sequences:

                                                            final_sequences_to_test.append([gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                             tag_stop + "/" + tag_context + "/" + "alternative stop" + stop,
                                                             detailed_tag_stop +  "/" + detailed_tag_context, start_in_frame_extended_fixed_length,
                                                             stop_in_frame_extended_fixed_length, current_stop_codon,
                                                             structure_dm6,
                                                             start_of_structure_relative_to_extended_window,
                                                             stop_of_structure_relative_to_extended_window, windows_list[0],
                                                             aligned_stop_index, comment])

                                                            included_sequences.append(new_stop_sequence)



                                        else:
                                            print("mutation of restriction sites")
                                            final_seq_stop_codon_mutated_rest_site_mutated, tag_rest, detailed_tag_rest = mutate_restriction_site(
                                                final_seq_stop_codon_mutated,
                                                site_replacements)
                                            tag = tag_stop + "/" + tag_rest
                                            detailed_tag = detailed_tag_stop + "/" + detailed_tag_rest



                                            final_check_on_stop_codons(final_seq_stop_codon_mutated_rest_site_mutated,
                                                                       stop_codons)

                                            if final_seq_stop_codon_mutated_rest_site_mutated not in included_sequences:
                                                final_sequences_to_test.append(
                                                    [gene_var, sp_var, final_seq_stop_codon_mutated_rest_site_mutated,
                                                     original_final_seq, tag + "/" + tag_context, detailed_tag + "/" + detailed_tag_context,
                                                     start_in_frame_extended_fixed_length,
                                                     stop_in_frame_extended_fixed_length, current_stop_codon, structure_dm6,
                                                     start_of_structure_relative_to_extended_window,
                                                     stop_of_structure_relative_to_extended_window, windows_list[0], aligned_stop_index, comment])

                                                selected_species.append(">" + sp_var)
                                                stop_codon_mutation.append(gene_var)
                                                restriction_site_mutation.append(gene_var)
                                                included_sequences.append(final_seq_stop_codon_mutated_rest_site_mutated)

                                            if replace_native_stop == True:
                                                if sp_var == "dm6":
                                                    # change native stop codon to another stops codons

                                                    native_stop_codon = final_seq_stop_codon_mutated_rest_site_mutated[
                                                                        current_stop_codon:current_stop_codon + 3]

                                                    other_stop_codons = [stop for stop in stop_codons if
                                                                         stop != native_stop_codon]

                                                    for stop in other_stop_codons:
                                                        new_stop_sequence = replace_native_stop_codon(
                                                            final_seq_stop_codon_mutated_rest_site_mutated,
                                                            current_stop_codon,
                                                            stop)

                                                        final_check_on_stop_codons(new_stop_sequence, stop_codons)

                                                        if new_stop_sequence not in included_sequences:

                                                            final_sequences_to_test.append([gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                             tag + "/" + tag_context + "/" + "alternative stop" + stop,
                                                             detailed_tag + "/" + detailed_tag_context, start_in_frame_extended_fixed_length,
                                                             stop_in_frame_extended_fixed_length, current_stop_codon,
                                                             structure_dm6,
                                                             start_of_structure_relative_to_extended_window,
                                                             stop_of_structure_relative_to_extended_window, windows_list[0],
                                                             aligned_stop_index, comment])

                                                            included_sequences.append(new_stop_sequence)


                                elif len(stop_codon_indexes) == 0:
                                    aligned_stop_index = delta_before_stop

                                    native_stop_codon_context, tag_context, detailed_tag_context = get_native_stop_context(transcript_ali,
                                                                                        position_in_ali_stop_codon_start,

                                                                                        sp_var)

                                    if region_type == "CDS":
                                        if 129 - stop_of_structure_relative_to_extended_window >= 15:
                                            # remove last 15 nt and put native stop codon context after
                                            comment = "last 15 nt were replaced/" + final_seq[-15:] + "_to_" + native_stop_codon_context
                                            final_seq = final_seq[:-15] + native_stop_codon_context
                                            current_stop_codon = find_stop_codon_indexes(final_seq)[0]


                                        else:
                                            # remove first 15 nt and put native stop codon context after
                                            comment = "first 15 nt were replaced/" + final_seq[:15] + "_to_" + native_stop_codon_context
                                            final_seq = final_seq[15:] + native_stop_codon_context
                                            current_stop_codon = find_stop_codon_indexes(final_seq)[0]


                                    elif region_type == "UTR":

                                        if start_of_structure_relative_to_extended_window >= 15:
                                            # remove last 15 nt and put native stop codon context BEFORE
                                            comment = "first 15 nt were replaced/" + final_seq[:15] + "_to_" + native_stop_codon_context
                                            final_seq = native_stop_codon_context + final_seq[15:]
                                            current_stop_codon = find_stop_codon_indexes(final_seq)[0]


                                        else:
                                            # remove first 15 nt and put native stop codon context BEFORE
                                            comment = "last 15 nt were replaced/" + final_seq[-15:] + "_to_" + native_stop_codon_context
                                            final_seq = native_stop_codon_context + final_seq[:-15]
                                            current_stop_codon = find_stop_codon_indexes(final_seq)[0]



                                    if all(site not in final_seq for site in site_replacements):
                                        print("no restriction sites")
                                        final_check_on_stop_codons(final_seq, stop_codons)
                                        if final_seq not in included_sequences:

                                            final_sequences_to_test.append(
                                                [gene_var, sp_var, final_seq, original_final_seq, "no mutation" + "/" + tag_context, "" + "/" + detailed_tag_context,
                                                 start_in_frame_extended_fixed_length,
                                                 stop_in_frame_extended_fixed_length,
                                                 current_stop_codon, structure_dm6,
                                                 start_of_structure_relative_to_extended_window,
                                                 stop_of_structure_relative_to_extended_window,windows_list[0],aligned_stop_index, comment])
                                            selected_species.append(">" + sp_var)
                                            no_mutation.append(gene_var)
                                            included_sequences.append(final_seq)

                                        if replace_native_stop == True:
                                            if sp_var == "dm6":
                                                # change native stop codon to another stops codons

                                                native_stop_codon = final_seq[
                                                                    current_stop_codon:current_stop_codon + 3]

                                                other_stop_codons = [stop for stop in stop_codons if
                                                                     stop != native_stop_codon]

                                                for stop in other_stop_codons:
                                                    new_stop_sequence = replace_native_stop_codon(
                                                        final_seq,
                                                        current_stop_codon,
                                                        stop)

                                                    if new_stop_sequence not in included_sequences:

                                                        final_sequences_to_test.append(
                                                            [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                             "no mutation" + "/" + tag_context + "/" +"alternative stop" + stop,
                                                             "" + "/" + detailed_tag_context, start_in_frame_extended_fixed_length,
                                                             stop_in_frame_extended_fixed_length, current_stop_codon,
                                                             structure_dm6,
                                                             start_of_structure_relative_to_extended_window,
                                                             stop_of_structure_relative_to_extended_window, windows_list[0],
                                                             aligned_stop_index, comment])

                                                        included_sequences.append(new_stop_sequence)


                                    else:
                                        print("mutation of restriction sites")
                                        final_seq_mutated, tag, detailed_tag = mutate_restriction_site(
                                            final_seq,
                                            site_replacements)
                                        final_check_on_stop_codons(final_seq_mutated, stop_codons)

                                        if final_seq_mutated not in included_sequences:
                                            final_sequences_to_test.append(
                                                [gene_var, sp_var, final_seq_mutated, original_final_seq, tag + "/" + tag_context,
                                                 detailed_tag + "/" + detailed_tag_context,
                                                 start_in_frame_extended_fixed_length,
                                                 stop_in_frame_extended_fixed_length,
                                                 current_stop_codon, structure_dm6,
                                                 start_of_structure_relative_to_extended_window,
                                                 stop_of_structure_relative_to_extended_window, windows_list[0], aligned_stop_index, comment])
                                            selected_species.append(">" + sp_var)
                                            restriction_site_mutation.append(gene_var)
                                            included_sequences.append(final_seq_mutated)

                                        if replace_native_stop == True:
                                            if sp_var == "dm6":
                                                # change native stop codon to another stops codons

                                                native_stop_codon = final_seq_mutated[
                                                                    current_stop_codon:current_stop_codon + 3]

                                                other_stop_codons = [stop for stop in stop_codons if
                                                                     stop != native_stop_codon]

                                                for stop in other_stop_codons:
                                                    new_stop_sequence = replace_native_stop_codon(
                                                        final_seq_mutated,
                                                        current_stop_codon,
                                                        stop)

                                                    final_check_on_stop_codons(new_stop_sequence, stop_codons)

                                                    if new_stop_sequence not in included_sequences:

                                                        final_sequences_to_test.append(
                                                            [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                             tag + "/" + tag_context + "/" +" alternative stop" + stop,
                                                             detailed_tag + "/" + detailed_tag_context, start_in_frame_extended_fixed_length,
                                                             stop_in_frame_extended_fixed_length, current_stop_codon,
                                                             structure_dm6,
                                                             start_of_structure_relative_to_extended_window,
                                                             stop_of_structure_relative_to_extended_window, windows_list[0],
                                                             aligned_stop_index, comment])

                                                        included_sequences.append(new_stop_sequence)
                            else:
                                excluded_species.append(">" + sp_var)

                    else:
                        excluded_species.append(">" + sp_var)

        else:
            print("window is not in frame cause I can not extend it to be in frame. this is end of the transcript")
            continue











    df = pd.DataFrame(final_sequences_to_test, columns=["gene_id", "specie", "seq", "original_seq", "tag", "detailed_tag", "start", "end", "stop_index_in_seq", "dm6_structure",
                                                        "start_predicted_structure_in_seq", "stop_predicted_structure_in_seq", "window_num", "distance_from_stop", "comment"])

    #assert that there are no duplicates
    assert len(df) == len(set(df["seq"])), "There are duplicates in the final sequences to test"
    #df = df.drop_duplicates(["gene_id", "specie", "seq", "original_seq", "tag", "detailed_tag"])


    # Count occurrences of each gene_id
    gene_counts = df["gene_id"].value_counts()

    # Create a new column 'gene_occurrence' based on 'gene_id'
    df["gene_occurrence"] = df["gene_id"].map(gene_counts)


    # Write the DataFrame to a CSV file




    #final check on stop codons



    for i in range(0, len(final_sequences_to_test)):
        sequence = final_sequences_to_test[i][2]
        final_check_on_stop_codons(sequence, stop_codons)

    exclude_sequences = []
    #final check on restriction sites

    restriction_sites = ["GATATC", "GCGGCCGC"]
    for i in range(0, len(final_sequences_to_test)):
        sequence = final_sequences_to_test[i][2]
        for restriction_site_var in restriction_sites:
            if restriction_site_var in sequence:
                print("Sequence", i, "has a restriction site:", restriction_site_var)
                exclude_sequences.append(final_sequences_to_test[i][2])

            else:
                #print("Sequence", i, "does not contain a restriction site:", restriction_site_var)
                continue


    print("these sequences has restriction sites even after mutation " + str(len(exclude_sequences)))

    #final check on 129 nt length
    for i in range(0, len(final_sequences_to_test)):
        sequence = final_sequences_to_test[i][2]
        if len(sequence) != 129:
            print("Sequence", i, "does not have 129 nt")
            exclude_sequences.append(final_sequences_to_test[i][2])

        else:
            continue

    df = df[~df["seq"].isin(exclude_sequences)]

    print("number of genes after parsing:", len(set(df["gene_id"])))
    print("number of sequences after parsing:", len(df["gene_id"]))

    print("Number of genes with multiple stops:", len(set(multiple_stops)))
    print("Number of seq with multiple stops:", len(multiple_stops))

    print("Number of genes with restriction site mutation:", len(set(restriction_site_mutation)))
    print("Number of seq with restriction site mutation:", len(restriction_site_mutation))

    print("Number of genes with no mutation:", len(set(no_mutation)))
    print("Number of seq with no mutation:", len(no_mutation))

    print("Number of genes with stop codon mutation:", len(set(stop_codon_mutation)))
    print("Number of seq with stop codon mutation:", len(stop_codon_mutation))


    return df




str_CDS_pr_unmode = str_CDS_pr




###ffor CDS_UTR structures
str_CDS_pr = str_CDS_pr_unmode[
    (str_CDS_pr_unmode.Start <= str_CDS_pr_unmode.End_CDS) & (str_CDS_pr_unmode.End >= str_CDS_pr_unmode.End_CDS)
]
# Cluster the rows by 'gene_id'
#str_CDS_pr = str_CDS_pr.cluster(by=["gene_id"])
# Write the PyRanges object to a GTF file
#str_CDS_pr.to_gtf("Selected_windows_for_library_parsing_several_windows_per_gene.gtf")

# Sort the PyRanges object by 'RNAz_p_score' and drop duplicate rows
str_CDS_pr = pr.PyRanges(
    str_CDS_pr.df.sort_values("RNAz_p_score", ascending=False).drop_duplicates(
        ["gene_id"]
    )
)
# Write the PyRanges object to a GTF file
str_CDS_pr.to_gtf("Selected_windows_for_library_parsing_one_window_per_gene.gtf")

# Read the GTF file into a pandas DataFrame
selected_windows = pr.read_gtf(
    "Selected_windows_for_library_parsing_one_window_per_gene.gtf", as_df=True
)
# Convert the 'RNAz_p_score' column to numeric
selected_windows["RNAz_p_score"] = pd.to_numeric(selected_windows["RNAz_p_score"])

df_CDS_UTR = create_library( selected_windows, "CDS_UTR", replace_native_stop=True)
df_CDS_UTR.to_csv("CDS_UTR_structures_library_with_ctop_codon_replacement.csv", index=False)




##################################################################################new version




############for CDS structures


# Open the file containing the selected genes and read the gene names into a list
with open(
    "SCR_genes_for_region_near_stop.tsv"
) as f:
    selected_genes_small_list = [line.split()[0].strip("'") for line in f]
# Remove the first element from the list (it's not a gene name)
selected_genes_small_list.pop(0)


#select CDS  structure with the distance from teh stop < 2000 nt


str_CDS_pr = str_CDS_pr_unmode[
    (abs(str_CDS_pr_unmode.End - str_CDS_pr_unmode.End_CDS) > 0) & (
                abs(str_CDS_pr_unmode.End - str_CDS_pr_unmode.End_CDS) <= 2000) & (
                str_CDS_pr_unmode.Start > str_CDS_pr_unmode.Start_CDS) & (
                str_CDS_pr_unmode.End - str_CDS_pr_unmode.End_CDS < 0)
    ]



#select genes from selected_genes_small_list

str_CDS_pr = str_CDS_pr[str_CDS_pr.gene_id.isin(selected_genes_small_list)]


#here use pyrange to cluster strcutures into locus and select the best one based on RNAz score

# Cluster the rows by 'gene_id'
str_CDS_pr = str_CDS_pr.cluster(by=["gene_id"])

#create nee colum as gene_id + cluster_id
str_CDS_pr.gene_id_cluster_id = str_CDS_pr.gene_id + "_" + str_CDS_pr.Cluster.astype(str)

# Sort the PyRanges object by 'RNAz_p_score' and drop duplicate rows
str_CDS_pr = pr.PyRanges(
    str_CDS_pr.df.sort_values("RNAz_p_score", ascending=False).drop_duplicates(
        ["gene_id_cluster_id"]
    )
)
# Write the PyRanges object to a GTF file
str_CDS_pr.to_gtf("Selected_windows_for_library_parsing_one_window_per_gene_before_stop.gtf")

# Read the GTF file into a pandas DataFrame
selected_windows = pr.read_gtf(
    "Selected_windows_for_library_parsing_one_window_per_gene_before_stop.gtf", as_df=True
)

# Convert the 'RNAz_p_score' column to numeric
selected_windows["RNAz_p_score"] = pd.to_numeric(selected_windows["RNAz_p_score"])
df_CDS = create_library_CDS_UTR(selected_windows, "CDS", replace_native_stop=True)
df_CDS.to_csv("CDS_structures_library.csv", index=False)






############for UTR structures


# Open the file containing the selected genes and read the gene names into a list
with open(
    "SCR_genes_for_region_near_stop.tsv"
) as f:
    selected_genes_small_list = [line.split()[0].strip("'") for line in f]
# Remove the first element from the list (it's not a gene name)
selected_genes_small_list.pop(0)


#select CDS  structure with the distance from teh stop < 2000 nt


str_CDS_pr = str_CDS_pr_unmode[
    (abs(str_CDS_pr_unmode.Start - str_CDS_pr_unmode.End_CDS) > 0) & (
                abs(str_CDS_pr_unmode.Start - str_CDS_pr_unmode.End_CDS) < 2000) & (
                str_CDS_pr_unmode.Start - str_CDS_pr_unmode.End_CDS > 0)
    ]



#select genes from selected_genes_small_list

str_CDS_pr = str_CDS_pr[str_CDS_pr.gene_id.isin(selected_genes_small_list)]


#here use pyrange to cluster strcutures into locus and select the best one based on RNAz score

# Cluster the rows by 'gene_id'
str_CDS_pr = str_CDS_pr.cluster(by=["gene_id"])

#create nee colum as gene_id + cluster_id
str_CDS_pr.gene_id_cluster_id = str_CDS_pr.gene_id + "_" + str_CDS_pr.Cluster.astype(str)

# Sort the PyRanges object by 'RNAz_p_score' and drop duplicate rows
str_CDS_pr = pr.PyRanges(
    str_CDS_pr.df.sort_values("RNAz_p_score", ascending=False).drop_duplicates(
        ["gene_id_cluster_id"]
    )
)
# Write the PyRanges object to a GTF file
str_CDS_pr.to_gtf("Selected_windows_for_library_parsing_one_window_per_gene_after_stop.gtf")

# Read the GTF file into a pandas DataFrame
selected_windows = pr.read_gtf(
    "Selected_windows_for_library_parsing_one_window_per_gene_after_stop.gtf", as_df=True
)

# Convert the 'RNAz_p_score' column to numeric
selected_windows["RNAz_p_score"] = pd.to_numeric(selected_windows["RNAz_p_score"])
df_CDS = create_library_CDS_UTR(selected_windows, "UTR", replace_native_stop=True)
df_CDS.to_csv("UTR_structures_library.csv", index=False)

######for specific gene
# gene_var = "FBgn0032465"
# region_type = "UTR"
# replace_native_stop = True
# coordinates_of_selected_structure = selected_windows
# #
# gene_clu_var = "FBgn0032465_191"


# Read the GTF file into a pandas DataFrame
selected_windows = pr.read_gtf(
    "Selected_windows_for_library_parsing_one_window_per_gene_after_stop.gtf", as_df=True
)

# Convert the 'RNAz_p_score' column to numeric
selected_windows["RNAz_p_score"] = pd.to_numeric(selected_windows["RNAz_p_score"])
df_CDS = create_library_CDS_UTR(selected_windows, "UTR", replace_native_stop=True)




df = pd.read_csv("UTR_structures_library.csv")












df = pd.read_csv("CDS_UTR_structures_library_with_ctop_codon_replacement.csv")


####here I will realign mutated sequence with dm6 (original one)
#iterate over genes in df

def align_two_seq (seq1, seq2):
    """
    This function aligns two sequences using the global alignment method with custom gap penalties.

    Parameters:
    seq1 (str): The first sequence to be aligned.
    seq2 (str): The second sequence to be aligned.

    Returns:
    tuple: A tuple containing the aligned sequences.

    Note:
    The function uses the global alignment method from the pairwise2 module in the BioPython library.
    The 'globalxs' method is used, which allows for identical characters to have a score of 1, otherwise 0.
    The same open and extend gap penalties are applied for both sequences.
    The function returns only one alignment (the best one) if there are multiple possible alignments.
    """
    alignment = pairwise2.align.globalxs(
    seq1,
    seq2,
    -10,
    -2,
    one_alignment_only=True)# x - No parameters. Identical characters have score of 1, otherwise 0. ; s -  Same open and extend gap penalties for both sequences.
    print(format_alignment(*alignment[0]))
    print(alignment[0][0])
    print(alignment[0][1])
    return (alignment[0][0], alignment[0][1])

evolutionary_replicates_seq_identity = []
for gene_var in set(df["gene_id"]):
    #select info in table for specific gene
    gene_info = df[df["gene_id"] == gene_var]
    #get the original sequence of dm6
    dm6_seq = gene_info[gene_info["specie"] == "dm6"]["original_seq"].values[0]
    #print(dm6_seq)
    #for each non dm6 specie extract the sequence and align it with dm6

    for specie in set(gene_info["specie"]):
        if specie != "dm6":
            specie_sequence = gene_info[gene_info["specie"] == specie]["seq"].values[0]
            aligned_seq_specie, aligned_dm6 = align_two_seq(specie_sequence, dm6_seq)
            print("aligned sequence")
            print(aligned_seq_specie)
            print("aligned dm6")
            print(aligned_dm6)

            seq_identity = sequence_identity(aligned_dm6, aligned_seq_specie, gaps='y')
            print("sequence identity")
            print(seq_identity)
            evolutionary_replicates_seq_identity.append([gene_var, specie, seq_identity])
            ali = Alignment([("dm6", aligned_dm6), (specie, aligned_seq_specie)])
            print(ali)


df_evo = pd.DataFrame(evolutionary_replicates_seq_identity, columns=["gene_id", "specie", "seq_identity"])

df_evo.to_csv("df_evo_structures_code_review.csv", index=False)


