#!/bin/bash

# last run: yyyy/mm/dd

# command format for cmsearch:
###	cmsearch -o file_full.out --tblout file_tbl.out cm genomic.gbff

# file path for rf profile(s)
   # example: '/mnt/c/Users/me/annotations/rfams/'
rfampath=''

mkdir cmsearch_output

rf='RF00174'
mkdir cmsearch_output/$rf
rfam="$rfampath""$rf".cm
echo $rf
echo $rfam

cd archaea # move into the directory where your *.zip sequence files are 
# this code works on data downloads from NCBI

for zip in *.zip
   do
   accession=$(echo $zip | cut -d'.' -f1-2)
   echo $accession
   outfile=../cmsearch_output/RF00174/"$accession"
   unzip -p $zip ncbi_dataset/data/$accession/genomic.gbff > genomic.gbff
   cmsearch -o "$outfile"_full.out --tblout "$outfile"_tbl.out $rfam genomic.gbff
done

rm genomic.gbff
cd ..