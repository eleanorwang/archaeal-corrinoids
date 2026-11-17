#!/bin/bash

# last run: yyyy/mm/dd

# command format for hmmsearch:
###	hmmsearch -o file_full.out --tblout file_tbl.out K00000 protein.faa

# file path for hmm profiles
   # example: '/mnt/c/Users/me/annotations/hmms/'
hmmpath=''

# hmms run:
hmm_arr=(K03394 K13540 K05934) ### <<< EDIT THIS ARRAY TO CHANGE WHICH HMMS TO RUN

cd archaea # move into the directory where your *.gz files are
for hmm in ${hmm_arr[@]}
	do
	mkdir ../hmmsearch_output/"$hmm"
	hmmfile="$hmmpath""$hmm".hmm
	echo running hmmsearch for $hmm
	
	for faa in *.faa
		do
		accession=$(echo $faa | cut -d'_' -f1-2) # example $accession: GCF_000025685.1
		echo $accession
		outfile=../hmmsearch_output/"$hmm"/"$accession"
		hmmsearch -o "$outfile"_full.out --tblout "$outfile"_tbl.out $hmmfile $faa
	done
done