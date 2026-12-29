# ---------------------------------------------------------------------------
# Original script of the authors. Only the folder of the input files was changed: it was a fixed path and is now the
# folder SCR_LIBRARY_DATA, or the current folder. Nothing else was touched.
# ---------------------------------------------------------------------------
import os
import warnings

import pandas as pd
import pyranges as pr
from pyaln import Alignment
import numpy as np
from pyaln.sequtils import sequence_identity
from Bio.pairwise2 import format_alignment



###########################################################111111111111111111111111111111
# Set the working directory to the path where the genome data is stored
os.chdir(
    os.environ.get("SCR_LIBRARY_DATA", ".")
)

# Open the file containing the selected genes and read the gene names into a list
with open(
    "SCR_genes_for_region_near_stop.tsv"
) as f:
    selected_genes = [line.split()[0].strip("'") for line in f]
# Remove the first element from the list (it's not a gene name)
selected_genes.pop(0)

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



# Filter the DataFrame to include only the selected genes
pd_CDS_start_stop = pd_CDS_start_stop[pd_CDS_start_stop["gene_id"].isin(selected_genes)]

def find_stop_codon_indexes(sequence):
    """
    This function finds the indexes of stop codons in a sequence.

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

def calc_seq_identity( sequence_ali, self_species_lst, excluded_species): ###change docs
    """
    This function calculates the sequence and structure identity of a given alignment.

    Parameters:

    sequence_ali (Alignment): An Alignment object containing the sequence alignment.
    self_species_lst (list): A list of species to be used as reference for the calculation.

    Returns:
    sorted_df (DataFrame): A DataFrame containing the sequence identity, structure identity, and score identity for each species. The DataFrame is sorted by score identity in descending order.

    Note:
    The function calculates the sequence and structure identity by comparing each species in the alignment to the species in self_species_lst. The score identity is calculated as 1 * structure identity - 0.5 * sequence identity.
    """

    #exclude species from ali
    sequence_ali = sequence_ali[[i for i in sequence_ali.names() if i not in excluded_species], :]


    # Calculate the sequence identity
    self_ali_seq = sequence_ali[self_species_lst, :]
    target_ali_seq = sequence_ali[[i for i in sequence_ali.names() if i not in self_species_lst], :]

    seq_identity = self_ali_seq.score_similarity(gaps="y", metrics="i", targets=target_ali_seq)


    seq_identity["specie"] = seq_identity.index
    seq_identity.columns = ["seq_identity", "specie"]

    # Apply the mask to the dataframe and sort it by score identity
    sorted_df = seq_identity.sort_values(
        by=["seq_identity"], ascending=[False]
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

def calc_mean_sd(seq_identity_df, selected_species, excluded_species):
    df_of_selected_species = seq_identity_df[~seq_identity_df["specie"].isin(excluded_species)]
    df_of_selected_species = df_of_selected_species[df_of_selected_species["specie"].isin(selected_species)]
    #calculate meand and sd of the seq_idenity
    current_mean = np.mean(df_of_selected_species["seq_identity"])
    current_sd = np.std(df_of_selected_species["seq_identity"])
    return current_mean, current_sd

def calc_fiiting_score_per_species(seq_identity_df, selected_species, excluded_species, target_mean, target_sd):
    """
    This function calculates the fitting score for each species. The fitting score is a measure of how close the mean and standard deviation of the sequence identity would be to the target mean and standard deviation if the species were included in the calculation.

    Parameters:
    seq_identity_df (DataFrame): A DataFrame containing the sequence identity for each species.
    selected_species (list): A list of species that have been selected to be included in the calculation.
    excluded_species (list): A list of species that have been excluded from the calculation.
    target_mean (float): The target mean sequence identity.
    target_sd (float): The target standard deviation of the sequence identity.

    Returns:
    fiting_score_df (DataFrame): A DataFrame containing the fitting score for each species. The DataFrame is sorted by fitting score in ascending order.

    Note:
    For each species not in excluded_species or selected_species, the function calculates what the new mean and standard deviation would be if the species were included. The fitting score for the species is then calculated as the sum of the absolute differences between the new mean and the target mean and the new standard deviation and the target standard deviation.
    The function returns a DataFrame containing the fitting score for each species, sorted in ascending order.
    """
    available_species = [i for i in seq_identity_df["specie"].tolist() if i not in excluded_species and i not in selected_species]

    scores = []
    for specie_var in available_species:
        # Calculate what the new mean and sd would be if we included this individual
        selected_species = selected_species + [specie_var]
        temp_mean, temp_sd = calc_mean_sd(seq_identity_df, selected_species, excluded_species)

        # Score how close the temporary mean and sd are to the target
        mean_diff = abs(target_mean - temp_mean)
        sd_diff = abs(target_sd - temp_sd)

        # Lower scores are better, it means the individual is bringing the distribution closer to the target
        score = mean_diff + sd_diff
        scores.append((specie_var, score))

    # Sort individuals based on score, ascending
    scores.sort(key=lambda x: x[1])

    # Create a DataFrame from the scores
    fiting_score_df = pd.DataFrame(scores, columns=["specie", "score"])

    return fiting_score_df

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

def select_species_based_on_fitting_score(seq_identity_per_species_per_gene, refence_mean, refence_sd):

    seq_identity_per_species_per_gene_df = pd.DataFrame(seq_identity_per_species_per_gene,
                                                        columns=["gene_id", "specie", "seq_identity", "final_seq"])

    #remove species with seq_identity = 1 and 0

    seq_identity_per_species_per_gene_df = seq_identity_per_species_per_gene_df[seq_identity_per_species_per_gene_df["seq_identity"] != 1]
    seq_identity_per_species_per_gene_df = seq_identity_per_species_per_gene_df[seq_identity_per_species_per_gene_df["seq_identity"] != 0]


    species_per_gene = seq_identity_per_species_per_gene_df.groupby("gene_id")["specie"].count()
    species_per_gene_df = pd.DataFrame(species_per_gene).reset_index().rename(columns={"specie": "specie_count"})

    seq_identity_per_species_per_gene_df = pd.merge(seq_identity_per_species_per_gene_df, species_per_gene_df,
                                                    on="gene_id")

    seq_identity_per_species_per_gene_df["sd"] = seq_identity_per_species_per_gene_df.groupby("gene_id")[
        "seq_identity"].transform("std")

    seq_identity_per_species_per_gene_df.sort_values(by=["specie_count", "sd"], inplace=True, ascending=[True, True])


    anchor_vector_of_seq_identity = []
    selected_sequence = []
    gene_species_dic = {}
    anchor_vector_of_seq_identity_to_save = []



    grouped_df = seq_identity_per_species_per_gene_df.groupby("gene_id", sort=False)
    for gene_var, group in grouped_df: # check the order
        print(group)


        if group["specie_count"].iloc[0] <= 3:
            anchor_vector_of_seq_identity += group["seq_identity"].tolist()
            anchor_vector_of_seq_identity_to_save += group["seq_identity"].tolist()
            selected_sequence += group["final_seq"].tolist()
        else:


            grouped_grouped_df = group.groupby("specie", sort=False)



            print("now i will select specie based on mean")
            summary = pd.DataFrame(columns=["specie", "fitting_score"])

            for sp_var, group_group in grouped_grouped_df:
                #print(group_group)

                temp_vector = anchor_vector_of_seq_identity + group_group["seq_identity"].tolist()
                temp_mean = np.mean(temp_vector)
                temp_sd = np.std(temp_vector)

                summary_row = group_group.copy()
                summary_row["fitting_score"] = (refence_mean - temp_mean) ** 2
                summary = pd.concat([summary, summary_row])
                #print(summary)


            summary.sort_values(by=["fitting_score"], inplace=True) #change fiitin score to penalty
            print(summary)

            selected_species = summary["specie"].tolist()[:1]
            print(selected_species)

            anchor_vector_of_seq_identity += summary["seq_identity"].tolist()[:1]
            print(summary["seq_identity"].tolist()[:1])

            print("now i will select specie based on mean and std")
            summary = pd.DataFrame(columns=["specie", "fitting_score"])

            #exclude from grouped_grouped_df the selected species




            for sp_var, group_group in grouped_grouped_df:
                # print(group_group)
                if group_group["specie"].iloc[0] not in selected_species:
                    temp_vector = anchor_vector_of_seq_identity + group_group["seq_identity"].tolist()
                    temp_mean = np.mean(temp_vector)
                    temp_sd = np.std(temp_vector)

                    summary_row = group_group.copy()
                    summary_row["fitting_score"] = (refence_mean - temp_mean) ** 2 + (refence_sd - temp_sd) ** 2
                    summary = pd.concat([summary, summary_row])
                # print(summary)

            summary.sort_values(by=["fitting_score"], inplace=True)  # change fiitin score to penalty
            print(summary)

            selected_species = selected_species + summary["specie"].tolist()[:1]
            print(selected_species)
            anchor_vector_of_seq_identity += summary["seq_identity"].tolist()[:1]
            print(summary["seq_identity"].tolist()[:2])

            gene_species_dic[gene_var] = selected_species
            #print(gene_species_dic)

            print(anchor_vector_of_seq_identity[-2:])

    return gene_species_dic, anchor_vector_of_seq_identity_to_save





# List to store final sequences to test
final_sequences_to_test = []
# Dictionary to store species to exclude for each gene
gene_species_to_exclude = {}
window_size_before_stop = 63
window_size_after_stop = 63
stop_num = 0
# Iterate over each gene in the list of selected windows
no_maf = []
genes_with_incorrect_local_CDS = []
bad_maf_ali = []
site_replacements = {"GATATC": "GAAATC", "GCGGCCGC": "GCAGCCGC"}
restriction_sites = ["GATATC", "GCGGCCGC"]

multiple_stops = []
restriction_site_mutation = []
no_mutation = []
stop_codon_mutation = []

refence_mean, refence_sd = 0.7629797, 0.1366912

seq_identity_per_species_per_gene = []
selected_sequences = []
seq_identity_per_dm6_per_gene = []
selected_dm6_seq = []


for gene_var in pd_CDS_start_stop["gene_id"].tolist():
    if gene_var == "FBgn0052823" and stop_num == 0:
       continue
    # Try to create an alignment from the fasta file
    try:
        # Create an alignment object from the fasta file for the current gene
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
        try:
            # Create an alignment object from the reverse fasta file for the current gene
            transcript_ali = Alignment(
                open(
                    "from_maf_to_fasta/"
                    + gene_var
                    + ".rev.fasta"
                ),
                fileformat="fasta",
            )
        except FileNotFoundError:
            # If the file is still not found, print an error message and continue to the next gene
            print("File not found: " + gene_var)
            no_maf.append(gene_var)
            continue

    # If the alignment has more than 2 sequences
    if transcript_ali.n_seqs() > 2:
        # Iterate over each sequence in the alignment
        for seq_var_name, seq_var_sequence in transcript_ali:
            # If the sequence name is "dm6"
            if seq_var_name == "dm6":
                # Convert the sequence to upper case and remove gaps
                dm6_seq = seq_var_sequence.upper()
                seq_without_gaps = dm6_seq.replace("-", "")

        # Get the PyRanges object for the current gene
        temp_df_CDS = pd_CDS_start_stop[pd_CDS_start_stop.gene_id == gene_var]
        print(temp_df_CDS)

        # Calculate the start and stop positions for the extended sequence
        extended_start = temp_df_CDS["End_CDS"].iloc[0] - 3  - window_size_before_stop
        extended_stop = temp_df_CDS["End_CDS"].iloc[0] + window_size_after_stop

        # Get the sequence of the window
        sequence_of_window = seq_without_gaps[
            extended_start:extended_stop
        ]

        print("sequence of window: " + sequence_of_window)

        # Get the alignment position of the start and stop codons
        position_in_ali_stop_codon_start = transcript_ali.position_in_ali(
            "dm6", temp_df_CDS["End_CDS"].iloc[0] - 3
        )
        try:
            position_in_ali_stop_codon_stop = transcript_ali.position_in_ali(
            "dm6", temp_df_CDS["End_CDS"].iloc[0]
        )
        except IndexError:
            # If the local coordinates of the end of the CDS are incorrect, print an error message and continue to the next gene
            print("wrong local coordinates of end of CDS")
            genes_with_incorrect_local_CDS.append(gene_var)
            continue

        # Get the alignment of the stop codon
        stop_codon_ali = transcript_ali[
            :, position_in_ali_stop_codon_start:position_in_ali_stop_codon_stop
        ]

        print(
            stop_codon_ali
        )

        # Get the alignment position of the start and stop of the window
        position_in_ali_window_start = transcript_ali.position_in_ali(
            "dm6", extended_start
        )
        try:
            position_in_ali_window_stop = transcript_ali.position_in_ali(
            "dm6", extended_stop )
            max_possible_shift_divided_by_three_to_right = window_size_after_stop + 3
            max_possible_shift_divided_by_three_to_left = window_size_before_stop
        except IndexError:

            # If the transcript length is less than the stop position, calculate the maximum possible shift
            print("transcript length is " + str(len(seq_without_gaps)))
            print("stop is at position " + str(temp_df_CDS["End_CDS"].iloc[0]))
            max_possible_shift = len(seq_without_gaps) - temp_df_CDS["End_CDS"].iloc[0]
            print("max possible shift is " + str(max_possible_shift))
            max_possible_shift_divided_by_three_to_right = max_possible_shift - (
                max_possible_shift % 3
            )
            print("max possible shift divided by 3 is " + str(max_possible_shift_divided_by_three_to_right))

            # Calculate the new stop position
            extended_stop = temp_df_CDS["End_CDS"].iloc[0] + max_possible_shift_divided_by_three_to_right
            print("new stop is " + str(extended_stop))
            position_in_ali_window_stop = transcript_ali.position_in_ali(
                "dm6", extended_stop - 1
            )

            position_in_ali_window_stop = position_in_ali_window_stop  +1
            max_possible_shift_divided_by_three_to_left = 129- max_possible_shift_divided_by_three_to_right

            position_in_ali_window_start = transcript_ali.position_in_ali(
                "dm6", temp_df_CDS["End_CDS"].iloc[0] - max_possible_shift_divided_by_three_to_left
            )

        # Get the alignment of the window
        window_ali = transcript_ali[
            :, position_in_ali_window_start:position_in_ali_window_stop
        ]

        print(
            window_ali
        )

        print("dm6 seq")
        print(window_ali.get_seq("dm6").replace("-", ""))

        assert len(window_ali.get_seq("dm6").replace("-", "")) == 129, "length is not 129"

        excluded_species = []

        # Define the list of stop codons
        stop_codons = ["TAA", "TAG", "TGA"]

        print("Now I am analysing dm6 sequence")
        #check dm6 sequence
        sp_var = "dm6"

        stop_codon_per_specie = check_Stop_codon_in_alignment (transcript_ali, position_in_ali_stop_codon_start, position_in_ali_stop_codon_stop, sp_var)


        if stop_codon_per_specie in stop_codons:
            print("stop codon is valid")

            # Get the position of the stop codon in the sequence
            temp_sp_position_in_seq_stop = transcript_ali.position_in_seq(
                sp_var, position_in_ali_stop_codon_start
            )
            print(" position of stop relative to" + sp_var + " sequence " + str(temp_sp_position_in_seq_stop))

            # Calculate the extended stop position
            temp_sp_str_stop_extended = (
                    temp_sp_position_in_seq_stop + max_possible_shift_divided_by_three_to_right
            )
            print(" position of extended stop relative to" + sp_var + " sequence " + str(temp_sp_str_stop_extended))

            # Calculate the extended start position
            temp_sp_str_start_extended = (
                    temp_sp_position_in_seq_stop - max_possible_shift_divided_by_three_to_left
            )
            print(" position of extended start relative to" + sp_var + "sequence " + str(temp_sp_str_start_extended))

            # Get the sequence and remove gaps
            sequence = transcript_ali.get_seq(sp_var).upper()
            sequence_without_gaps = sequence.replace("-", "")

            if temp_sp_str_start_extended > 0 and temp_sp_str_stop_extended < len(sequence_without_gaps):

                # Get the final sequence from the sequence without gaps
                final_seq = sequence_without_gaps[
                            temp_sp_str_start_extended:temp_sp_str_stop_extended
                            ]

                print("final sequence of structure from " + sp_var + ": " + final_seq)

                print(len(final_seq))

                # Find the stop codon indexes in the final sequence
                stop_codon_indexes = find_stop_codon_indexes(final_seq)

                print("indexes of stops: " + str(stop_codon_indexes))
                # Get the length of the final sequence before removing stops
                length_before_removing_stops = len(final_seq)

                print("how many stops in structure: " + str(len(stop_codon_indexes)))
                # If there is more than one stop codon in the final sequence
                if len(final_seq) % 3 != 0:
                    print(sp_var)
                    print(
                        "structure for another specie is not in frame. i will change specie"
                    )
                    excluded_species.append(sp_var)
                    print("specie was excluded")
                elif len(final_seq) != 129:

                    print("dm6")
                    print(sequence_of_window)
                    print(sp_var)
                    print(final_seq)
                    excluded_species.append(sp_var)
                    print("specie was excluded")
                    raise TypeError("length is not 129")
                else:

                    if len(stop_codon_indexes) != 0:

                        if final_seq not in selected_dm6_seq:

                            seq_identity_per_dm6_per_gene.append(
                                [gene_var, sp_var, "", final_seq])

                            selected_dm6_seq.append(final_seq)

                        else:

                            excluded_species.append(sp_var)

                    elif len(stop_codon_indexes) == 0:
                        excluded_species.append(sp_var)
                        print("specie was excluded")
                        # raise TypeError("no stop in other drosophilas")

            else:
                excluded_species.append(sp_var)
                print("specie was excluded")

        else:
            excluded_species.append(sp_var)
            print("specie was excluded")
#here I checked dm6 sequence and now I will check other species

        if "dm6" not in excluded_species:

            selected_species = ["dm6"]
            sorted_df = calc_seq_identity(window_ali, selected_species, excluded_species)

            # Calculate the 90th percentile of 'seq_identity'
            percentile = sorted_df.seq_identity.quantile(0.9)
            # Filter the DataFrame to include only rows where 'seq_identity' is less than or equal to the 70th percentile
            # and 'seq_identity' is greater than 0
            too_similar_seq = sorted_df.loc[sorted_df["seq_identity"] > percentile]
            too_similar_seq = [e[0:] for e in too_similar_seq["specie"].tolist()]


            excluded_species = excluded_species + too_similar_seq
            print(excluded_species)
            print("here I removed similar species")


            #calculate seq identity relative to dm6 sequence
            sorted_df_seq_identity_dm6 = calc_seq_identity(window_ali, list(set(selected_species)),
                                                       list(set(excluded_species)))




            for sp_var in sorted_df_seq_identity_dm6["specie"].tolist():

                stop_codon_per_specie = check_Stop_codon_in_alignment(transcript_ali, position_in_ali_stop_codon_start,
                                              position_in_ali_stop_codon_stop, sp_var)

                if stop_codon_per_specie in stop_codons:
                    print("stop codon is valid")

                     # Get the position of the stop codon in the sequence
                    temp_sp_position_in_seq_stop = transcript_ali.position_in_seq(
                            sp_var, position_in_ali_stop_codon_start
                        )
                    print(" position of stop relative to"  + sp_var +  " sequence " + str(temp_sp_position_in_seq_stop))

                    # Calculate the extended stop position
                    temp_sp_str_stop_extended = (
                            temp_sp_position_in_seq_stop + max_possible_shift_divided_by_three_to_right
                        )
                    print(" position of extended stop relative to"  + sp_var +  " sequence "  + str(temp_sp_str_stop_extended))

                     # Calculate the extended start position
                    temp_sp_str_start_extended = (
                            temp_sp_position_in_seq_stop - max_possible_shift_divided_by_three_to_left
                    )
                    print(" position of extended start relative to"  + sp_var +  "sequence "  + str(temp_sp_str_start_extended))




                    # Get the sequence and remove gaps
                    sequence = transcript_ali.get_seq(sp_var).upper()
                    sequence_without_gaps = sequence.replace("-", "")

                    if temp_sp_str_start_extended > 0 and temp_sp_str_stop_extended < len(sequence_without_gaps):

                        # Get the final sequence from the sequence without gaps
                        final_seq = sequence_without_gaps[
                                temp_sp_str_start_extended:temp_sp_str_stop_extended
                            ]
                        original_final_seq = final_seq

                        print("final sequence of structure from " + sp_var + ": " + final_seq)

                        print(len(final_seq))

                        # Find the stop codon indexes in the final sequence
                        stop_codon_indexes = find_stop_codon_indexes(final_seq)

                        print("indexes of stops: " + str(stop_codon_indexes))
                        # Get the length of the final sequence before removing stops
                        length_before_removing_stops = len(final_seq)

                        print("how many stops in structure: " + str(len(stop_codon_indexes)))
                        # If there is more than one stop codon in the final sequence
                        if len(final_seq) % 3 != 0:
                            print(sp_var)
                            print(
                                    "structure for another specie is not in frame. i will change specie"
                                )
                            excluded_species.append(sp_var)
                            print("specie was excluded")
                        elif len(final_seq) != 129:

                            print("dm6")
                            print(sequence_of_window)
                            print(sp_var)
                            print(final_seq)
                            excluded_species.append(sp_var)
                            print("specie was excluded")
                            raise TypeError("length is not 129")
                        else:

                            if len(stop_codon_indexes) !=0:

                                if final_seq not in selected_sequences and final_seq not in selected_dm6_seq:

                                    seq_identity_per_species_per_gene.append([gene_var, sp_var, sorted_df_seq_identity_dm6.loc[sp_var, "seq_identity"], final_seq])
                                    selected_sequences.append(final_seq)

                                    if sorted_df_seq_identity_dm6.loc[sp_var, "seq_identity"] == 1:
                                        print("dm6")
                                        print(sequence_of_window)
                                        print(sp_var)
                                        print(final_seq)
                                        print( original_final_seq )
                                        excluded_species.append(sp_var)

                                        raise TypeError("duplicate here")



                                else:

                                    excluded_species.append(sp_var)
                                    print("specie was excluded")

                            elif len(stop_codon_indexes) == 0:
                                excluded_species.append(sp_var)
                                print("specie was excluded")
                                #raise TypeError("no stop in other drosophilas")

                    else:
                        excluded_species.append(sp_var)
                        print("specie was excluded")

                else:
                    excluded_species.append(sp_var)
                    print("specie was excluded")

        else:
            raise TypeError("dm6 was excluded")




# def select_species_based_on_fitting_score (seq_identity_per_species_per_gene, refence_mean, refence_sd):
#     seq_identity_per_species_per_gene_df = pd.DataFrame(seq_identity_per_species_per_gene,
#                                                         columns=["gene_id", "specie", "seq_identity", "final_seq"])
#
#     # calculate how many species per gene I have
#
#     species_per_gene = seq_identity_per_species_per_gene_df.groupby("gene_id")["specie"].count()
#     columns = ["gene_id", "specie_count"]
#     species_per_gene = pd.DataFrame(species_per_gene).reset_index()
#     species_per_gene.columns = columns
#
#     # merge
#
#     seq_identity_per_species_per_gene_df = pd.merge(seq_identity_per_species_per_gene_df, species_per_gene,
#                                                     on="gene_id")
#
#     # calculate sd for each species in the gene
#
#     seq_identity_per_species_per_gene_df["sd"] = seq_identity_per_species_per_gene_df.groupby("gene_id")[
#         "seq_identity"].transform("std")
#
#     # sort by specie count and sd
#     seq_identity_per_species_per_gene_df = seq_identity_per_species_per_gene_df.sort_values(by=["specie_count", "sd"],
#                                                                                             ascending=[True, True])
#
#     anchor_vecttor_of_seq_identity = []
#     selected_sequence = []
#     gene_species_dic = {}
#     for gene_var in seq_identity_per_species_per_gene_df["gene_id"].tolist():
#         n = 0
          #obtain a view of the dataframe corresponding to rows of this gene id
 #         gene_subset_df = ... loc
#         if seq_identity_per_species_per_gene_df.loc[
#             seq_identity_per_species_per_gene_df["gene_id"] == gene_var, "specie_count"].iloc[0] <= 3:
#             anchor_vecttor_of_seq_identity = anchor_vecttor_of_seq_identity + seq_identity_per_species_per_gene_df.loc[
#                 seq_identity_per_species_per_gene_df["gene_id"] == gene_var, "seq_identity"].tolist()
#             selected_sequence = selected_sequence + seq_identity_per_species_per_gene_df.loc[
#                 seq_identity_per_species_per_gene_df["gene_id"] == gene_var, "final_seq"].tolist()
#         else:
#             n = 1
#             # print(len(anchor_vecttor_of_seq_identity))
#             populationDF = seq_identity_per_species_per_gene_df.loc[
#                            seq_identity_per_species_per_gene_df["gene_id"] == gene_var, :]
#             for sp_var in populationDF["specie"].tolist():
#                 temp_vector = anchor_vecttor_of_seq_identity + populationDF.loc[
#                     populationDF["specie"] == sp_var, "seq_identity"].tolist()
#                 temp_mean = np.mean(temp_vector)
#                 temp_sd = np.std(temp_vector)
#
#                 fitting_score = (temp_mean - refence_mean) ** 2 + (temp_sd - refence_sd) ** 2
#                 populationDF.loc[populationDF["specie"] == sp_var, "fitting_score"] = fitting_score
#
#             populationDF = populationDF.sort_values(by=["fitting_score"], ascending=[True])
#
#             #iterate over species in the populationDF , check that its final sequence not in selected_sequence and select 3
#             selected_species = []
#             excluded_species = []
#
#             for sp_var in populationDF["specie"].tolist():
#                 print(sp_var)
#                 if len(selected_species) < 3 and len(excluded_species) + len(selected_species) < len(populationDF):
#
#                     if populationDF.loc[populationDF["specie"] == sp_var, "final_seq"].tolist()[0] not in selected_sequence:
#                         selected_sequence.append(populationDF.loc[populationDF["specie"] == sp_var, "final_seq"].tolist()[0])
#                         selected_species.append(sp_var)
#                         print("selected")
#                     else:
#                         print("excluded")
#                         excluded_species.append(sp_var)
#
#
#             gene_species_dic[gene_var] = selected_species
#             anchor_vecttor_of_seq_identity = anchor_vecttor_of_seq_identity + populationDF.loc[
#                 populationDF["specie"].isin(selected_species), "seq_identity"].tolist()
#         if n != 0:
#             print(gene_var)
#             print(populationDF)
#             print(selected_species)
#
#     return gene_species_dic



gene_species_dic, anchor_vector_of_seq_identity_save =  select_species_based_on_fitting_score(seq_identity_per_species_per_gene, refence_mean, refence_sd)




# List to store final sequences to test
final_sequences_to_test = []
# Dictionary to store species to exclude for each gene
gene_species_to_exclude = {}

window_size_before_stop = 63
window_size_after_stop = 63
stop_num = 0
# Iterate over each gene in the list of selected windows
no_maf = []
genes_with_incorrect_local_CDS = []
bad_maf_ali = []
site_replacements = {"GATATC": "GAAATC", "GCGGCCGC": "GCAGCCGC"}
restriction_sites = ["GATATC", "GCGGCCGC"]



multiple_stops = []
restriction_site_mutation = []
no_mutation = []
stop_codon_mutation = []

refence_mean, refence_sd = 0.7629797, 0.1366912
seq_identity_per_species_per_gene = []
selected_sequences = []


for gene_var in gene_species_dic:
    if gene_var == "FBgn0052823" and stop_num == 0:
       continue
    # Try to create an alignment from the fasta file
    try:
        # Create an alignment object from the fasta file for the current gene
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
        try:
            # Create an alignment object from the reverse fasta file for the current gene
            transcript_ali = Alignment(
                open(
                    "from_maf_to_fasta/"
                    + gene_var
                    + ".rev.fasta"
                ),
                fileformat="fasta",
            )
        except FileNotFoundError:
            # If the file is still not found, print an error message and continue to the next gene
            print("File not found: " + gene_var)
            no_maf.append(gene_var)
            continue

    # If the alignment has more than 2 sequences
    if transcript_ali.n_seqs() > 2:
        # Iterate over each sequence in the alignment
        for seq_var_name, seq_var_sequence in transcript_ali:
            # If the sequence name is "dm6"
            if seq_var_name == "dm6":
                # Convert the sequence to upper case and remove gaps
                dm6_seq = seq_var_sequence.upper()
                seq_without_gaps = dm6_seq.replace("-", "")

        # Get the PyRanges object for the current gene
        temp_df_CDS = pd_CDS_start_stop[pd_CDS_start_stop.gene_id == gene_var]
        print(temp_df_CDS)

        # Calculate the start and stop positions for the extended sequence
        extended_start = temp_df_CDS["End_CDS"].iloc[0] - 3  - window_size_before_stop
        extended_stop = temp_df_CDS["End_CDS"].iloc[0] + window_size_after_stop

        # Get the sequence of the window
        sequence_of_window = seq_without_gaps[
            extended_start:extended_stop
        ]

        print("sequence of window: " + sequence_of_window)

        # Get the alignment position of the start and stop codons
        position_in_ali_stop_codon_start = transcript_ali.position_in_ali(
            "dm6", temp_df_CDS["End_CDS"].iloc[0] - 3
        )
        try:
            position_in_ali_stop_codon_stop = transcript_ali.position_in_ali(
            "dm6", temp_df_CDS["End_CDS"].iloc[0]
        )
        except IndexError:
            # If the local coordinates of the end of the CDS are incorrect, print an error message and continue to the next gene
            print("wrong local coordinates of end of CDS")
            genes_with_incorrect_local_CDS.append(gene_var)
            continue

        # Get the alignment of the stop codon
        stop_codon_ali = transcript_ali[
            :, position_in_ali_stop_codon_start:position_in_ali_stop_codon_stop
        ]

        print(
            stop_codon_ali
        )

        # Get the alignment position of the start and stop of the window
        position_in_ali_window_start = transcript_ali.position_in_ali(
            "dm6", extended_start
        )
        try:
            position_in_ali_window_stop = transcript_ali.position_in_ali(
            "dm6", extended_stop )
            max_possible_shift_divided_by_three_to_right = window_size_after_stop + 3
            max_possible_shift_divided_by_three_to_left = window_size_before_stop
        except IndexError:

            # If the transcript length is less than the stop position, calculate the maximum possible shift
            print("transcript length is " + str(len(seq_without_gaps)))
            print("stop is at position " + str(temp_df_CDS["End_CDS"].iloc[0]))
            max_possible_shift = len(seq_without_gaps) - temp_df_CDS["End_CDS"].iloc[0]
            print("max possible shift is " + str(max_possible_shift))
            max_possible_shift_divided_by_three_to_right = max_possible_shift - (
                max_possible_shift % 3
            )
            print("max possible shift divided by 3 is " + str(max_possible_shift_divided_by_three_to_right))

            # Calculate the new stop position
            extended_stop = temp_df_CDS["End_CDS"].iloc[0] + max_possible_shift_divided_by_three_to_right
            print("new stop is " + str(extended_stop))
            position_in_ali_window_stop = transcript_ali.position_in_ali(
                "dm6", extended_stop - 1
            )

            position_in_ali_window_stop = position_in_ali_window_stop  +1
            max_possible_shift_divided_by_three_to_left = 129- max_possible_shift_divided_by_three_to_right

            position_in_ali_window_start = transcript_ali.position_in_ali(
                "dm6", temp_df_CDS["End_CDS"].iloc[0] - max_possible_shift_divided_by_three_to_left
            )

        # Get the alignment of the window
        window_ali = transcript_ali[
            :, position_in_ali_window_start:position_in_ali_window_stop
        ]

        print(
            window_ali
        )

        print("dm6 seq")
        print(window_ali.get_seq("dm6").replace("-", ""))

        assert len(window_ali.get_seq("dm6").replace("-", "")) == 129, "length is not 129"


        # Define the list of stop codons
        stop_codons = ["TAA", "TAG", "TGA"]

        # Initialize a counter
        n = 0

        excluded_species = []
        selected_species = []
        for sp_var in ["dm6"] + gene_species_dic[gene_var]:

            n += 1
            print("iteration " + str(n))
            print("selected species")
            print(selected_species)
            print("excluded species")
            print(excluded_species)
            print("analysing " + sp_var + " specie")

            stop_codon_per_specie = check_Stop_codon_in_alignment (transcript_ali, position_in_ali_stop_codon_start, position_in_ali_stop_codon_stop, sp_var)

                # If the stop codon is valid
            if stop_codon_per_specie in stop_codons:
                print("stop codon is valid")

                 # Get the position of the stop codon in the sequence
                temp_sp_position_in_seq_stop = transcript_ali.position_in_seq(
                        sp_var, position_in_ali_stop_codon_start
                    )
                print(" position of stop relative to"  + sp_var +  " sequence " + str(temp_sp_position_in_seq_stop))

                # Calculate the extended stop position
                temp_sp_str_stop_extended = (
                        temp_sp_position_in_seq_stop + max_possible_shift_divided_by_three_to_right
                    )
                print(" position of extended stop relative to"  + sp_var +  " sequence "  + str(temp_sp_str_stop_extended))

                 # Calculate the extended start position
                temp_sp_str_start_extended = (
                        temp_sp_position_in_seq_stop - max_possible_shift_divided_by_three_to_left
                )
                print(" position of extended start relative to"  + sp_var +  "sequence "  + str(temp_sp_str_start_extended))




                # Get the sequence and remove gaps
                sequence = transcript_ali.get_seq(sp_var).upper()
                sequence_without_gaps = sequence.replace("-", "")


                if temp_sp_str_start_extended > 0 and temp_sp_str_stop_extended < len(sequence_without_gaps):

                    # Get the final sequence from the sequence without gaps
                    final_seq = sequence_without_gaps[
                            temp_sp_str_start_extended:temp_sp_str_stop_extended
                        ]
                    original_final_seq = final_seq

                    assert len(final_seq) == 129, "length is not 129"
                    print("final sequence of structure from " + sp_var + ": " + final_seq)

                    # Find the stop codon indexes in the final sequence
                    stop_codon_indexes = find_stop_codon_indexes(final_seq)

                    print("indexes of stops: " + str(stop_codon_indexes))
                    # Get the length of the final sequence before removing stops
                    length_before_removing_stops = len(final_seq)

                    print("how many stops in structure: " + str(len(stop_codon_indexes)))
                    # If there is more than one stop codon in the final sequence
                    if len(final_seq) % 3 != 0:
                        print(sp_var)
                        print(
                                "structure for another specie is not in frame. i will change specie"
                            )
                        excluded_species.append(sp_var)
                    else:

                        if len(stop_codon_indexes) == 1:
                            print("only one stop in other drosophilas")
                            if all(site not in final_seq for site in site_replacements):

                                final_check_on_stop_codons(final_seq, stop_codons)
                                if final_seq not in selected_sequences:
                                    final_sequences_to_test.append(
                                            [gene_var, sp_var, final_seq, original_final_seq, "no mutation", "",
                                             temp_sp_str_start_extended, temp_sp_str_stop_extended,
                                             stop_codon_indexes[0]])
                                    selected_sequences.append(final_seq)


                                if sp_var == "dm6":
                                    #change native stop codon to another stops codons

                                    native_stop_codon = final_seq[stop_codon_indexes[0]:stop_codon_indexes[0] + 3]

                                    other_stop_codons = [stop for stop in stop_codons if stop != native_stop_codon]

                                    for stop in other_stop_codons:
                                        new_stop_sequence= replace_native_stop_codon(final_seq,stop_codon_indexes[0], stop )
                                        if new_stop_sequence not in selected_sequences:
                                            final_sequences_to_test.append(
                                                [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                 "alternative stop" + stop, "",
                                                 temp_sp_str_start_extended, temp_sp_str_stop_extended,
                                                 stop_codon_indexes[0]])

                                            selected_sequences.append(new_stop_sequence)



                                no_mutation.append(gene_var)
                            else:
                                print("mutation of restriction sites")
                                final_seq_mutated, tag, detailed_tag = mutate_restriction_site(final_seq,
                                                                                                   site_replacements)
                                final_check_on_stop_codons(final_seq_mutated, stop_codons)

                                if final_seq_mutated not in selected_sequences:
                                    final_sequences_to_test.append(
                                            [gene_var, sp_var, final_seq_mutated, original_final_seq, tag, detailed_tag,
                                             temp_sp_str_start_extended, temp_sp_str_stop_extended,
                                             stop_codon_indexes[0]])
                                    selected_sequences.append(final_seq_mutated)


                                if sp_var == "dm6":
                                    # change native stop codon to another stops codons

                                    native_stop_codon = final_seq_mutated[stop_codon_indexes[0]:stop_codon_indexes[0] + 3]

                                    other_stop_codons = [stop for stop in stop_codons if stop != native_stop_codon]

                                    for stop in other_stop_codons:
                                        new_stop_sequence =  replace_native_stop_codon(final_seq_mutated, stop_codon_indexes[0], stop)

                                        final_check_on_stop_codons(new_stop_sequence, stop_codons)

                                        if new_stop_sequence not in selected_sequences:
                                            final_sequences_to_test.append(
                                                [gene_var, sp_var, new_stop_sequence, original_final_seq, tag + "/" + "alternative stop" + stop, detailed_tag,
                                             temp_sp_str_start_extended, temp_sp_str_stop_extended,
                                             stop_codon_indexes[0]])
                                            selected_sequences.append(new_stop_sequence)

                                restriction_site_mutation.append(gene_var)
                        elif len(stop_codon_indexes) > 1:
                            print("more than one stop in other drosophilas")
                            multiple_stops.append(gene_var)

                            aligned_stop_index = max_possible_shift_divided_by_three_to_left


                            mutation_patterns = [{"TAA": "TTA", "TAG": "TAT", "TGA": "TTA"}]

                            #mutation_patterns = [{"TAA": "TTA", "TAG": "TAT", "TGA": "TTA"},
                             #                    {"TAA": "TAT", "TAG": "TGG", "TGA": "TGG"}]

                            for mutation_pattern in mutation_patterns:
                                sequence_stop_codon_mutated, tag_stop, detailed_tag_stop = replace_stop_codon(final_seq,
                                                                                                              mutation_pattern,
                                                                                                              aligned_stop_index)

                                if all(site not in sequence_stop_codon_mutated for site in site_replacements):
                                    final_check_on_stop_codons(sequence_stop_codon_mutated, stop_codons)
                                    if sequence_stop_codon_mutated not in selected_sequences:
                                        final_sequences_to_test.append(
                                            [gene_var, sp_var, sequence_stop_codon_mutated, original_final_seq, tag_stop,
                                             detailed_tag_stop, temp_sp_str_start_extended, temp_sp_str_stop_extended,
                                             aligned_stop_index])
                                        selected_sequences.append(sequence_stop_codon_mutated)

                                    if sp_var == "dm6":
                                        # change native stop codon to another stops codons

                                        native_stop_codon = sequence_stop_codon_mutated[
                                                            aligned_stop_index:aligned_stop_index + 3]

                                        other_stop_codons = [stop for stop in stop_codons if stop != native_stop_codon]

                                        for stop in other_stop_codons:
                                            new_stop_sequence = replace_native_stop_codon(sequence_stop_codon_mutated,
                                                                                          aligned_stop_index, stop)
                                            final_check_on_stop_codons(new_stop_sequence, stop_codons)
                                            if new_stop_sequence not in selected_sequences:
                                                final_sequences_to_test.append(
                                                    [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                     tag_stop + "/" + "alternative stop" + stop,
                                                     detailed_tag_stop, temp_sp_str_start_extended,
                                                     temp_sp_str_stop_extended, aligned_stop_index])
                                                selected_sequences.append(new_stop_sequence)

                                else:
                                    sequence_stop_codon_mutated_rest_site_mutated, tag_rest, detailed_tag_rest = mutate_restriction_site(
                                        sequence_stop_codon_mutated, site_replacements)
                                    tag = tag_stop + "/" + tag_rest
                                    detailed_tag = detailed_tag_stop + "/" + detailed_tag_rest
                                    final_check_on_stop_codons(sequence_stop_codon_mutated_rest_site_mutated, stop_codons)
                                    if sequence_stop_codon_mutated_rest_site_mutated not in selected_sequences:
                                        final_sequences_to_test.append(
                                            [gene_var, sp_var, sequence_stop_codon_mutated_rest_site_mutated,
                                             original_final_seq, tag, detailed_tag, temp_sp_str_start_extended,
                                             temp_sp_str_stop_extended, aligned_stop_index])
                                        selected_sequences.append(sequence_stop_codon_mutated_rest_site_mutated)
                                    if sp_var == "dm6":
                                        # change native stop codon to another stops codons

                                        native_stop_codon = sequence_stop_codon_mutated_rest_site_mutated[
                                                            aligned_stop_index:aligned_stop_index + 3]

                                        other_stop_codons = [stop for stop in stop_codons if stop != native_stop_codon]

                                        for stop in other_stop_codons:
                                            new_stop_sequence = replace_native_stop_codon(
                                                sequence_stop_codon_mutated_rest_site_mutated, aligned_stop_index,
                                                stop)
                                            final_check_on_stop_codons(new_stop_sequence, stop_codons)
                                            if new_stop_sequence not in selected_sequences:
                                                final_sequences_to_test.append(
                                                    [gene_var, sp_var, new_stop_sequence, original_final_seq,
                                                     tag + "/" + "alternative stop" + stop, detailed_tag,
                                                     temp_sp_str_start_extended, temp_sp_str_stop_extended,
                                                     aligned_stop_index])
                                                selected_sequences.append(new_stop_sequence)

                                stop_codon_mutation.append(gene_var)
                                restriction_site_mutation.append(gene_var)

                        elif len(stop_codon_indexes) == 0:
                            excluded_species.append(sp_var)
                            raise TypeError("no stop in other drosophilas")

                else:
                    excluded_species.append(sp_var)

            else:
                excluded_species.append( sp_var)













df = pd.DataFrame(final_sequences_to_test, columns=["gene_id", "specie", "seq", "original_seq", "tag", "detailed_tag", "start", "end", "stop_index"])

#df = df.drop_duplicates(["gene_id", "specie", "seq", "original_seq", "tag", "detailed_tag"])

##assert that there are no duplicates
assert len(df) == len(set(df["seq"])), "there are duplicates"


# Count occurrences of each gene_id
gene_counts = df["gene_id"].value_counts()

# Create a new column 'gene_occurrence' based on 'gene_id'
df["gene_occurrence"] = df["gene_id"].map(gene_counts)

for i in range(0, len(final_sequences_to_test)):
    sequence = final_sequences_to_test[i][2]
    final_check_on_stop_codons(sequence, stop_codons)

exclude_sequences = []
# final check on restriction sites

restriction_sites = ["GATATC", "GCGGCCGC"]
for i in range(0, len(final_sequences_to_test)):
    sequence = final_sequences_to_test[i][2]
    for restriction_site_var in restriction_sites:
        if restriction_site_var in sequence:
            print("Sequence", i, "has a restriction site:", restriction_site_var)
            exclude_sequences.append(final_sequences_to_test[i][2])

        else:
            # print("Sequence", i, "does not contain a restriction site:", restriction_site_var)
            continue

# final check on 129nt length

for i in range(0, len(final_sequences_to_test)):
    sequence = final_sequences_to_test[i][2]
    if len(sequence) != 129:
        print("Sequence", i, "does not have 129nt")
        exclude_sequences.append(final_sequences_to_test[i][2])

print("these sequences has restriction sites even after mutation " + str(len(exclude_sequences)))
print("I will exclude them")

df = df[~df["seq"].isin(exclude_sequences)]

# Write the DataFrame to a CSV file

df.to_csv("final_sequences_to_test_area_around_stop_code_review_version2.csv", index=False)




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





####here I will realign mutated sequence with dm6 (original one)
#iterate over genes in df











from Bio import pairwise2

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

df_evo.to_csv("df_evo_structures_code_review_2.csv", index=False)






import csv

with open('anchor_vector_of_seq_identity_save.csv', 'w', newline='') as myfile:
    wr = csv.writer(myfile, quoting=csv.QUOTE_ALL, delimiter='\n')
    wr.writerow(anchor_vector_of_seq_identity_save)



