# ---------------------------------------------------------------------------
# Original script of the authors. Only the folder of the input files was changed: it was a fixed path and is now the
# folder SCR_LIBRARY_DATA, or the current folder. Nothing else was touched.
# ---------------------------------------------------------------------------
#upload list of genes from Jungreis

#read finallibrary.fasta

#"__around_stop__dm6" should be in fasta id and gene_id in list
#only first appearance matters

#instead of stop codon there should be TAAA

#write to file final_library_negative.fasta

#from file FLYBASE_SCR_gene_IDs.txt get the list of gene_ids

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

import os
# Set the working directory to the path where the genome data is stored
os.chdir(
    os.environ.get("SCR_LIBRARY_DATA", ".")
)
def final_check_on_restriction_sites(sequence):
    restriction_sites = ["GATATC", "GCGGCCGC"]

    for restriction_site_var in restriction_sites:
        if restriction_site_var in sequence:
            raise TypeError("The sequence contains a restriction site")

        else:
            #print("Sequence", i, "does not contain a restriction site:", restriction_site_var)
            continue


Jungreis_gene_ids = file1 = [line.strip()for line in open("FLYBASE_SCR_gene_IDs.txt").readlines()]
len(Jungreis_gene_ids)

stop_codons = ["TAA", "TAG", "TGA"]
n=0
c = 9970
processed_genes = []
with open("final_library_negative.fasta", 'w') as negative_contols_fasta:
    for record in SeqIO.parse("final_library.fasta", "fasta"):
        print(record.id)
        print(record.description)
        if  "__around_stop__dm6" in record.description:
            gene_id = record.description.split(" ")[1].split("__")[0]
            print(gene_id)
            if gene_id in Jungreis_gene_ids:
                if gene_id not in processed_genes:
                    if n <=10:
                        #get the sequence
                        seq = str(record.seq)
                        print(seq)
                        print(seq[63:66])
                        neg_seq = seq[:63] + "TAAA" + seq[66:]
                        print(seq)
                        final_check_on_restriction_sites(neg_seq)
                        #write to file
                        c = c + 1
                        neg_record_id = "droscr." + str(c)
                        neg_record_description = neg_record_id + " " + gene_id + "__around_stop__dm6_TAAA"
                        neg_seq_record = SeqRecord(Seq(neg_seq), id=neg_record_id, description=neg_record_description)
                        SeqIO.write(neg_seq_record, negative_contols_fasta, 'fasta')
                        processed_genes.append(gene_id)
                        n = n + 1
        else:
            continue

n = 0
processed_genes = []
with open("final_library_positive.fasta", 'w') as positive_contols_fasta:
    for record in SeqIO.parse("final_library.fasta", "fasta"):
        print(record.id)
        print(record.description)
        if  "__around_stop__dm6" in record.description:
            gene_id = record.description.split(" ")[1].split("__")[0]
            print(gene_id)
            if gene_id in Jungreis_gene_ids:
                if gene_id not in processed_genes:
                    if n <=5 :
                        #get the sequence
                        seq = str(record.seq)
                        print(seq)
                        print(seq[63:66])
                        neg_seq = seq[:63] + "TTC" + seq[66:]
                        final_check_on_restriction_sites(neg_seq)
                        print(seq)
                        #write to file
                        c = c + 1
                        neg_record_id = "droscr." + str(c)
                        neg_record_description = neg_record_id + " " + gene_id + "__around_stop__dm6_TTC"
                        neg_seq_record = SeqRecord(Seq(neg_seq), id=neg_record_id, description=neg_record_description)
                        SeqIO.write(neg_seq_record, positive_contols_fasta, 'fasta')
                        processed_genes.append(gene_id)
                        n = n + 1
        else:
            continue