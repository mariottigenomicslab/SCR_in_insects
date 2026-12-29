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
import random

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord



# Set the working directory to the path where the genome data is stored
os.chdir(
    os.environ.get("SCR_LIBRARY_DATA", ".")
)




files_to_process = ['final_sequences_to_test_area_around_stop_code_review_version2.csv']
gene_native_stop_codon = {}
for file_var in files_to_process:
    print(file_var)
    with open(file_var, 'r') as file:
        for line in file:
            if "FBgn" in line:
                gene_id = line.split(",")[0]
                if gene_id not in gene_native_stop_codon and "alternative stop" not in line:
                    if len(line.split(",")) < 11:
                        native_stop_codon_index = int(line.split(",")[8])
                        gene_native_stop_codon[gene_id] = line.split(",")[2][native_stop_codon_index:native_stop_codon_index+3]
                    else:
                        native_stop_codon_index =  int(line.split("]/")[1].split(",")[3])
                        gene_native_stop_codon[gene_id] = line.split(",")[2][native_stop_codon_index:native_stop_codon_index+3]
                seq = line.split(",")[2]
                print("seq before conversion")
                print(seq)
                species = line.split(",")[1]
                original_seq = line.split(",")[3]
                tag = line.split(",")[4]
                tag = tag.split("//")
                for change_record in reversed(tag):
                    if "no mutation" in change_record:
                        print("no mutation")
                    elif "_to_" in change_record:
                        print("mutation of stop codons")
                        stops_mutated = change_record.split("/")
                        n = 0
                        for stop in stops_mutated:
                            #if stop is not empty

                            if stop:
                                stop = stop.strip("mutation of ")

                                stop_original = stop.split("_to_")[0]

                                print(stop.split("_to_"))
                                stop_new = stop.split("_to_")[1]

                                detailed_tag = line.split(",")[5]
                                detailed_tag = detailed_tag.split("//")[0]
                                stops_coordinates = detailed_tag.split("/")

                                coordinates_of_stop = stops_coordinates[n].strip('"')
                                print(stops_coordinates)
                                print(coordinates_of_stop)

                                seq = seq[:int(coordinates_of_stop)] + stop_original + seq[int(coordinates_of_stop)+3:]
                                n += 1
                    elif "GATATC" in change_record:
                        print("mutation of GATATC, 1 attepmt")
                        print(line.split("]/")[0].split("/["))
                        detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                        print(detailed_tag)

                        is_list = isinstance(detailed_tag, list)

                        if is_list:
                            for restr_index in detailed_tag:

                                seq = seq[:int(restr_index)] + "GATATC" + seq[int(restr_index)+6:]
                        else:
                            seq = seq[:int(detailed_tag)] + "GATATC" + seq[int(detailed_tag)+6:]

                        if "GCGGCCGC" in change_record:
                            print("mutation of GCGGCCGC  1 attepmt")

                            detailed_tag = line.split("]/")[1].split("[")[1].split(", ")
                            seq = seq[:int(detailed_tag[0])] + "GCGGCCGC" + seq[int(detailed_tag[0]) + 8:]

                    elif  "GCGGCCGC" in change_record:
                        print("mutation of GCGGCCGC  1 attepmt")
                        if gene_id == "FBgn0030434":
                            detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                            seq = seq[:int(detailed_tag[0])] + "ACGGCCGC" + seq[int(detailed_tag[0]) + 8:]


                        else:
                            detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                            print(detailed_tag)
                            #check if the "detailed tag" is a list

                            is_list = isinstance(detailed_tag, list)

                            if is_list:
                                for restr_index in detailed_tag:
                                    seq = seq[:int(restr_index)] + "GCGGCCGC" + seq[int(restr_index) + 8:]
                                    print("i am mutating GCGGCCGC at position " + str(restr_index))
                            else:

                                seq = seq[:int(detailed_tag)] + "GCGGCCGC" + seq[int(detailed_tag) + 8:]

                    elif "alternative stop" in change_record:

                        if len(line.split(",")) < 11:
                            aligned_stop_codon_index = line.split(",")[8]
                            seq = seq[:int(aligned_stop_codon_index)] + gene_native_stop_codon[gene_id] + seq[int(aligned_stop_codon_index)+3:]
                        else:
                            aligned_stop_codon_index = line.split("]/")[1].split(",")[3]
                            seq = seq[:int(aligned_stop_codon_index)] + gene_native_stop_codon[gene_id] + seq[int(aligned_stop_codon_index)+3:]


                print("seq after conversion")
                print(seq)
                print("original seq")
                print(original_seq)
                print(species)
                print(gene_id)
                print(file_var)



                if seq == original_seq:
                    print("The sequence is the same as the original sequence")
                else:
                    raise AssertionError("The sequence is not the same as the original sequence")





    break





files_to_process = ["UTR_structures_library.csv"]
gene_native_stop_codon = {}
for file_var in files_to_process:
    print(file_var)
    with open(file_var, 'r') as file:
        for line in file:
            if "FBgn" in line:
                gene_id = line.split(",")[0]
                if gene_id not in gene_native_stop_codon and "alternative stop" not in line:

                        native_stop_codon_index = 6
                        gene_native_stop_codon[gene_id] = line.split(",")[2][native_stop_codon_index:native_stop_codon_index+3]

                seq = line.split(",")[2]
                print("seq before conversion")
                print(seq)
                species = line.split(",")[1]
                original_seq = line.split(",")[3]
                tag = line.split(",")[4]
                tag = tag.split("//")
                for change_record in reversed(tag):
                    if "no mutation" in change_record:
                        print("no mutation")
                    elif "_to_" in change_record and "only_for_native_stop_codon_context_mutation" not in change_record:
                        print("mutation of stop codons")
                        stops_mutated = change_record.split("/")
                        n = 0
                        for stop in stops_mutated:
                            #if stop is not empty

                            if stop:
                                stop = stop.strip("mutation of ")

                                stop_original = stop.split("_to_")[0]

                                print(stop.split("_to_"))
                                stop_new = stop.split("_to_")[1]

                                detailed_tag = line.split(",")[5]
                                detailed_tag = detailed_tag.split("//")[0]
                                stops_coordinates = detailed_tag.split("/")

                                coordinates_of_stop = stops_coordinates[n].strip('"')
                                print(stops_coordinates)
                                print(coordinates_of_stop)

                                seq = seq[:int(coordinates_of_stop)] + stop_original + seq[int(coordinates_of_stop)+3:]
                                n += 1
                    elif "GATATC" in change_record:
                        print("mutation of GATATC, 1 attepmt")
                        print(line.split("]/")[0].split("/["))
                        detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                        print(detailed_tag)

                        is_list = isinstance(detailed_tag, list)

                        if is_list:
                            for restr_index in detailed_tag:

                                seq = seq[:int(restr_index)] + "GATATC" + seq[int(restr_index)+6:]
                        else:
                            seq = seq[:int(detailed_tag)] + "GATATC" + seq[int(detailed_tag)+6:]

                    elif  "GCGGCCGC" in change_record:
                        print("mutation of GCGGCCGC  1 attepmt")
                        if gene_id == "FBgn0030434":
                            detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                            seq = seq[:int(detailed_tag[0])] + "ACGGCCGC" + seq[int(detailed_tag[0]) + 8:]


                        else:
                            detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                            print(detailed_tag)
                            #check if the "detailed tag" is a list

                            is_list = isinstance(detailed_tag, list)

                            if is_list:
                                for restr_index in detailed_tag:
                                    seq = seq[:int(restr_index)] + "GCGGCCGC" + seq[int(restr_index) + 8:]
                                    print("i am mutating GCGGCCGC at position " + str(restr_index))
                            else:

                                seq = seq[:int(detailed_tag)] + "GCGGCCGC" + seq[int(detailed_tag) + 8:]


                print("seq after conversion")
                print(seq)
                print("original seq")
                print(original_seq)
                print(species)
                print(gene_id)
                print(file_var)

                print(seq[15:])
                print(original_seq[15:])



                if seq [15:] == original_seq[15:]:
                    print("The sequence is the same as the original sequence")
                else:

                    print("second attaemp with coordinates correction")
                    gene_id = line.split(",")[0]
                    if gene_id not in gene_native_stop_codon and "alternative stop" not in line:
                        native_stop_codon_index = 6
                        gene_native_stop_codon[gene_id] = line.split(",")[2][
                                                          native_stop_codon_index:native_stop_codon_index + 3]

                    seq = line.split(",")[2]
                    print("seq before conversion")
                    print(seq)
                    species = line.split(",")[1]
                    original_seq = line.split(",")[3]
                    tag = line.split(",")[4]
                    tag = tag.split("//")
                    for change_record in reversed(tag):
                        if "no mutation" in change_record:
                            print("no mutation")
                        elif "_to_" in change_record  and "only_for_native_stop_codon_context_mutation" not in change_record:
                            print("mutation of stop codons")
                            stops_mutated = change_record.split("/")
                            n = 0
                            for stop in stops_mutated:
                                # if stop is not empty

                                if stop:
                                    stop = stop.strip("mutation of ")

                                    stop_original = stop.split("_to_")[0]

                                    print(stop.split("_to_"))
                                    stop_new = stop.split("_to_")[1]

                                    detailed_tag = line.split(",")[5]
                                    detailed_tag = detailed_tag.split("//")[0]
                                    stops_coordinates = detailed_tag.split("/")

                                    coordinates_of_stop = stops_coordinates[n].strip('"')
                                    print(stops_coordinates)
                                    print(coordinates_of_stop)

                                    if int(coordinates_of_stop) + 15< 129:

                                        seq = seq[:int(coordinates_of_stop) + 15] + stop_original + seq[
                                                                                               int(coordinates_of_stop) + 15 + 3:]
                                        n += 1
                                    else:
                                        n += 1
                        elif "GATATC" in change_record:
                            print("mutation of GATATC, 1 attepmt")
                            print(line.split("]/")[0].split("/["))
                            detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                            print(detailed_tag)

                            is_list = isinstance(detailed_tag, list)

                            if is_list:
                                for restr_index in detailed_tag:
                                    if int(restr_index)  < 129:
                                        seq = seq[:int(restr_index) ] + "GATATC" + seq[int(restr_index)  + 6:]

                            else:
                                if int(detailed_tag)  < 129:
                                    seq = seq[:int(detailed_tag) ] + "GATATC" + seq[int(detailed_tag)  + 6:]

                        elif "GCGGCCGC" in change_record:
                            print("mutation of GCGGCCGC  1 attepmt")



                            detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                            print(detailed_tag)
                            # check if the "detailed tag" is a list

                            is_list = isinstance(detailed_tag, list)

                            if is_list:
                                for restr_index in detailed_tag:
                                    if int(restr_index)  < 129:
                                        seq = seq[:int(restr_index) ] + "GCGGCCGC" + seq[int(restr_index)  + 8:]
                                        print("i am mutating GCGGCCGC at position " + str(int(restr_index) ))
                            else:
                                if int(detailed_tag)  < 129:
                                    seq = seq[:int(detailed_tag) ] + "GCGGCCGC" + seq[int(detailed_tag)  + 8:]

                    print("seq after conversion")
                    print(seq)
                    print("original seq")
                    print(original_seq)
                    print(species)
                    print(gene_id)
                    print(file_var)

                    print(seq[15:])
                    print(original_seq[:-15])

                    if seq[15:] == original_seq[:-15]:
                        print("The sequence is the same as the original sequence")
                    else:
                        raise AssertionError("The sequence is not the same as the original sequence")

    break



excluded_sequences = ["CGCAAGGCACAGCGCGATCAGGCCATCAAGGTGGCAAAGGAACAGAAGCGCGCCGTTAAGGCCGCCAAGAAGGCTGCTGCCCCCGCTCCCGCCAAGAAGTCCGCGCCCAAGCAGAAGCGGTAAACAAC"]
files_to_process = ["CDS_structures_library.csv"]
gene_native_stop_codon = {}
for file_var in files_to_process:
    print(file_var)
    with open(file_var, 'r') as file:
        for line in file:
            if "FBgn" in line:
                gene_id = line.split(",")[0]
                if gene_id not in gene_native_stop_codon and "alternative stop" not in line:

                        native_stop_codon_index = 120
                        gene_native_stop_codon[gene_id] = line.split(",")[2][native_stop_codon_index:native_stop_codon_index+3]

                seq = line.split(",")[2]
                if len(seq) == 129:
                    print("seq before conversion")
                    print(seq)
                    species = line.split(",")[1]
                    original_seq = line.split(",")[3]
                    tag = line.split(",")[4]
                    tag = tag.split("//")
                    for change_record in reversed(tag):
                        if "no mutation" in change_record:
                            print("no mutation")
                        elif "_to_" in change_record and "only_for_native_stop_codon_context_mutation" not in change_record:
                            print("mutation of stop codons")
                            stops_mutated = change_record.split("/")
                            n = 0
                            for stop in stops_mutated:
                                #if stop is not empty

                                if stop:
                                    stop = stop.strip("mutation of ")

                                    stop_original = stop.split("_to_")[0]

                                    print(stop.split("_to_"))
                                    stop_new = stop.split("_to_")[1]

                                    detailed_tag = line.split(",")[5]
                                    detailed_tag = detailed_tag.split("//")[0]
                                    stops_coordinates = detailed_tag.split("/")

                                    coordinates_of_stop = stops_coordinates[n].strip('"')
                                    print(stops_coordinates)
                                    print(coordinates_of_stop)

                                    seq = seq[:int(coordinates_of_stop)] + stop_original + seq[int(coordinates_of_stop)+3:]
                                    n += 1
                        elif "GATATC" in change_record:
                            print("mutation of GATATC, 1 attepmt")
                            print(line.split("]/")[0].split("/["))
                            detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                            print(detailed_tag)

                            is_list = isinstance(detailed_tag, list)

                            if is_list:
                                for restr_index in detailed_tag:

                                    seq = seq[:int(restr_index)] + "GATATC" + seq[int(restr_index)+6:]
                            else:
                                seq = seq[:int(detailed_tag)] + "GATATC" + seq[int(detailed_tag)+6:]

                        elif  "GCGGCCGC" in change_record:
                            print("mutation of GCGGCCGC  1 attepmt")
                            if gene_id == "FBgn0030434":
                                detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                                seq = seq[:int(detailed_tag[0])] + "ACGGCCGC" + seq[int(detailed_tag[0]) + 8:]


                            else:
                                detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                                print(detailed_tag)
                                #check if the "detailed tag" is a list

                                is_list = isinstance(detailed_tag, list)

                                if is_list:
                                    for restr_index in detailed_tag:
                                        seq = seq[:int(restr_index)] + "GCGGCCGC" + seq[int(restr_index) + 8:]
                                        print("i am mutating GCGGCCGC at position " + str(restr_index))
                                else:

                                    seq = seq[:int(detailed_tag)] + "GCGGCCGC" + seq[int(detailed_tag) + 8:]


                    print("seq after conversion")
                    print(seq)
                    print("original seq")
                    print(original_seq)
                    print(species)
                    print(gene_id)
                    print(file_var)

                    print(seq[:-15])
                    print(original_seq[:-15])



                    if seq [:-15] == original_seq[:-15]:
                        print("The sequence is the same as the original sequence")
                    else:

                        print("second attaemp with coordinates correction")
                        gene_id = line.split(",")[0]
                        if gene_id not in gene_native_stop_codon and "alternative stop" not in line:
                            native_stop_codon_index = 6
                            gene_native_stop_codon[gene_id] = line.split(",")[2][
                                                              native_stop_codon_index:native_stop_codon_index + 3]

                        seq = line.split(",")[2]
                        print("seq before conversion")
                        print(seq)
                        species = line.split(",")[1]
                        original_seq = line.split(",")[3]
                        tag = line.split(",")[4]
                        tag = tag.split("//")
                        for change_record in reversed(tag):
                            if "no mutation" in change_record:
                                print("no mutation")
                            elif "_to_" in change_record  and "only_for_native_stop_codon_context_mutation" not in change_record:
                                print("mutation of stop codons")
                                stops_mutated = change_record.split("/")
                                n = 0
                                for stop in stops_mutated:
                                    # if stop is not empty

                                    if stop:
                                        stop = stop.strip("mutation of ")

                                        stop_original = stop.split("_to_")[0]

                                        print(stop.split("_to_"))
                                        stop_new = stop.split("_to_")[1]

                                        detailed_tag = line.split(",")[5]
                                        detailed_tag = detailed_tag.split("//")[0]
                                        stops_coordinates = detailed_tag.split("/")

                                        coordinates_of_stop = stops_coordinates[n].strip('"')
                                        print(stops_coordinates)
                                        print(coordinates_of_stop)

                                        if int(coordinates_of_stop) -15 > 0:

                                            seq = seq[:int(coordinates_of_stop) -15] + stop_original + seq[
                                                                                                   int(coordinates_of_stop) -15 + 3:]
                                            n += 1
                                        else:
                                            n += 1
                            elif "GATATC" in change_record:
                                print("mutation of GATATC, 1 attepmt")
                                print(line.split("]/")[0].split("/["))
                                detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                                print(detailed_tag)

                                is_list = isinstance(detailed_tag, list)

                                if is_list:
                                    for restr_index in detailed_tag:
                                        if int(restr_index)  < 129:
                                            seq = seq[:int(restr_index) ] + "GATATC" + seq[int(restr_index)  + 6:]

                                else:
                                    if int(detailed_tag)  < 129:
                                        seq = seq[:int(detailed_tag) ] + "GATATC" + seq[int(detailed_tag)  + 6:]

                            elif "GCGGCCGC" in change_record:
                                print("mutation of GCGGCCGC  1 attepmt")



                                detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                                print(detailed_tag)
                                # check if the "detailed tag" is a list

                                is_list = isinstance(detailed_tag, list)

                                if is_list:
                                    for restr_index in detailed_tag:
                                        if int(restr_index)  < 129:
                                            seq = seq[:int(restr_index) ] + "GCGGCCGC" + seq[int(restr_index)  + 8:]
                                            print("i am mutating GCGGCCGC at position " + str(int(restr_index) ))
                                else:
                                    if int(detailed_tag)  < 129:
                                        seq = seq[:int(detailed_tag) ] + "GCGGCCGC" + seq[int(detailed_tag)  + 8:]

                        print("seq after conversion")
                        print(seq)
                        print("original seq")
                        print(original_seq)
                        print(species)
                        print(gene_id)
                        print(file_var)

                        print(seq[:-15])
                        print(original_seq[15:])

                        if seq[:-15] == original_seq[15:]:
                            print("The sequence is the same as the original sequence")
                        else:
                            raise AssertionError("The sequence is not the same as the original sequence")
                else:
                    print("The sequence is too short to be tested")
                    excluded_sequences.append([seq, len(seq), gene_id, species])

    break
#df = pd.DataFrame(excluded_sequences, columns=["sequence", "length", "gene_id", "species"])




files_to_process = ['CDS_UTR_structures_library_with_ctop_codon_replacement.csv']
gene_native_stop_codon = {}
for file_var in files_to_process:
    print(file_var)
    with open(file_var, 'r') as file:
        for line in file:
            if "FBgn" in line:
                gene_id = line.split(",")[0]
                if gene_id not in gene_native_stop_codon and "alternative stop" not in line:
                    if len(line.split(",")) < 16:
                        native_stop_codon_index = int(line.split(",")[8])
                        gene_native_stop_codon[gene_id] = line.split(",")[2][native_stop_codon_index:native_stop_codon_index+3]
                    else:
                        native_stop_codon_index =  int(line.split("]/")[1].split(",")[3])
                        gene_native_stop_codon[gene_id] = line.split(",")[2][native_stop_codon_index:native_stop_codon_index+3]
                seq = line.split(",")[2]
                print("seq before conversion")
                print(seq)
                species = line.split(",")[1]
                original_seq = line.split(",")[3]
                tag = line.split(",")[4]
                tag = tag.split("//")
                for change_record in reversed(tag):
                    if "no mutation" in change_record:
                        print("no mutation")
                    elif "_to_" in change_record:
                        print("mutation of stop codons")
                        stops_mutated = change_record.split("/")
                        n = 0
                        for stop in stops_mutated:
                            #if stop is not empty

                            if stop:
                                stop = stop.strip("mutation of ")

                                stop_original = stop.split("_to_")[0]

                                print(stop.split("_to_"))
                                stop_new = stop.split("_to_")[1]

                                detailed_tag = line.split(",")[5]
                                detailed_tag = detailed_tag.split("//")[0]
                                stops_coordinates = detailed_tag.split("/")

                                coordinates_of_stop = stops_coordinates[n].strip('"')
                                print(stops_coordinates)
                                print(coordinates_of_stop)

                                seq = seq[:int(coordinates_of_stop)] + stop_original + seq[int(coordinates_of_stop)+3:]
                                n += 1
                    elif "GATATC" in change_record:
                        print("mutation of GATATC, 1 attepmt")
                        print(line.split("]/")[0].split("/["))
                        detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                        print(detailed_tag)

                        is_list = isinstance(detailed_tag, list)

                        if is_list:
                            for restr_index in detailed_tag:

                                seq = seq[:int(restr_index)] + "GATATC" + seq[int(restr_index)+6:]
                        else:
                            seq = seq[:int(detailed_tag)] + "GATATC" + seq[int(detailed_tag)+6:]

                    elif  "GCGGCCGC" in change_record:
                        print("mutation of GCGGCCGC  1 attepmt")
                        if gene_id == "FBgn0030434":
                            detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                            seq = seq[:int(detailed_tag[0])] + "ACGGCCGC" + seq[int(detailed_tag[0]) + 8:]


                        else:
                            detailed_tag = line.split("]/")[0].split("[")[1].split(", ")
                            print(detailed_tag)
                            #check if the "detailed tag" is a list

                            is_list = isinstance(detailed_tag, list)

                            if is_list:
                                for restr_index in detailed_tag:
                                    seq = seq[:int(restr_index)] + "GCGGCCGC" + seq[int(restr_index) + 8:]
                                    print("i am mutating GCGGCCGC at position " + str(restr_index))
                            else:

                                seq = seq[:int(detailed_tag)] + "GCGGCCGC" + seq[int(detailed_tag) + 8:]

                    elif "alternative stop" in change_record:

                        if len(line.split(",")) < 16:
                            aligned_stop_codon_index = line.split(",")[8]
                            seq = seq[:int(aligned_stop_codon_index)] + gene_native_stop_codon[gene_id] + seq[int(aligned_stop_codon_index)+3:]
                        else:
                            aligned_stop_codon_index = line.split("]/")[1].split(",")[3]
                            seq = seq[:int(aligned_stop_codon_index)] + gene_native_stop_codon[gene_id] + seq[int(aligned_stop_codon_index)+3:]


                print("seq after conversion")
                print(seq)
                print("original seq")
                print(original_seq)
                print(species)
                print(gene_id)
                print(file_var)



                if seq == original_seq:
                    print("The sequence is the same as the original sequence")
                else:
                    raise AssertionError("The sequence is not the same as the original sequence")





    break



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

def final_check_on_restriction_sites(sequence):
    restriction_sites = ["GATATC", "GCGGCCGC"]

    for restriction_site_var in restriction_sites:
        if restriction_site_var in sequence:
            raise TypeError("The sequence contains a restriction site")

        else:
            #print("Sequence", i, "does not contain a restriction site:", restriction_site_var)
            continue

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

stop_codons = ["TAA", "TAG", "TGA"]
excluded_sequences = ["CGCAAGGCACAGCGCGATCAGGCCATCAAGGTGGCAAAGGAACAGAAGCGCGCCGTTAAGGCCGCCAAGAAGGCTGCTGCCCCCGCTCCCGCCAAGAAGTCCGCGCCCAAGCAGAAGCGGTAAACAAC"]
#iterate over file and create big fasta file with all sequences

files_to_process = ['CDS_UTR_structures_library_with_ctop_codon_replacement.csv', 'CDS_structures_library.csv', 'UTR_structures_library.csv',   'final_sequences_to_test_area_around_stop_code_review_version2.csv']
processed_sequences = []
#count how many sequences i have in each file

n = 1
with open("final_library.fasta", 'w') as aa_fa,  open("final_library_info.csv", 'w') as csv_file:
    for file_var in files_to_process:
        sequences_in_file = 0
        sequences_to_record = 0
        print(file_var)
        with open(file_var, 'r') as file:
            for line in file:
                if "FBgn" in line:
                    sequences_in_file += 1
                    gene_id = line.split(",")[0]
                    seq = line.split(",")[2]
                    if seq not in excluded_sequences:
                        if seq not in processed_sequences:

                            final_check_on_stop_codons(seq, stop_codons)
                            #print(seq)
                            try:
                                final_check_on_restriction_sites(seq)
                            except TypeError:
                                print("The sequence contains a restriction site")
                                print(seq)
                                print(gene_id)
                                print(file_var)
                                raise TypeError("The sequence contains a restriction site")

                                excluded_sequences.append(seq)
                                continue


                            if file_var == 'CDS_UTR_structures_library_with_ctop_codon_replacement.csv':
                                location = "CDS_UTR"
                            elif file_var == 'CDS_structures_library.csv':
                                location = "CDS"
                            elif file_var == 'UTR_structures_library.csv':
                                location = "UTR"
                            elif file_var == 'final_sequences_to_test_area_around_stop_code_review_version2.csv':
                                location = "around_stop"


                            seq_id = "droscr." + str(n)
                            seq_record = SeqRecord(Seq(seq), id=seq_id, description=  gene_id + "__" + location + "__" + line.split(",")[1])
                            SeqIO.write(seq_record, aa_fa, 'fasta')
                            n = n + 1
                            sequences_to_record += 1
                            processed_sequences.append(seq)
                            csv_file.write(line.strip("\n") + "," + location + ","+ seq_id + "\n")
                        else:
                            print("The sequence is excluded because of duplicates")
                            print(gene_id)
                            print(line.split(",")[1])
                            print(file_var)
                            print(seq)
                            #raise TypeError("The sequence is a duplicate")

                            continue
                    else:
                        print("The sequence is excluded because of restriction sites")
                        continue
                else:
                    continue
        print("The number of sequences in the file is:")
        print(sequences_in_file)
        print("The number of sequences that were processed is:")
        print(n)
        print("The number of sequences that were recorded is:")
        print(sequences_to_record)



print("The sequences that were excluded from the final library are:")
print(excluded_sequences)
print("The number of sequences that were excluded from the final library is:")
print(len(excluded_sequences))
print("The number of sequences that were included in the final library is:")
print(len(processed_sequences))
print("The number of sequences that were processed:")
print(n)
