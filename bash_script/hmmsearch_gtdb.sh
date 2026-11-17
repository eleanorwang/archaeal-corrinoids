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

   for gz in *.gz # example of $gz: RS_GCF_000025685.1_protein.faa.gz
      do
      accession=$(echo $gz | cut -d'_' -f2-3) # example $accession: GCF_000025685.1
      acc_full=$(echo $gz | cut -d'_' -f1-3) # example $acc_full: RS_GCF_000025685.1
      # echo $accession
      outfile=../hmmsearch_output/"$ko"/"$accession"
      gunzip -k $gz
      echo *.faa
      hmmsearch -o "$outfile"_full.out --tblout "$outfile"_tbl.out $hmmfile *.faa
      rm *.faa
   done
done
cd ..