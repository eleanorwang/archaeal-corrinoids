# the following code reads hmmsearch tabular output and processes it into different forms of excel/dataframe compatible files

### module import
import numpy as np
import pandas as pd

import Bio
from Bio import SeqIO
from Bio import SearchIO
from collections import defaultdict
from Bio.SeqUtils.CheckSum import seguid

import pyhmmer
import datetime



### hmm dataframes
ko_list = pd.read_csv("../../hmms/kofams/ko_list", sep='\t')
   # downloadable from https://www.genome.jp/ftp/db/kofam/ 
hmm_PGAP_tsv = pd.read_csv("../../hmms/PGAP/hmm_PGAP.tsv", sep='\t')
   # downloadable from https://ftp.ncbi.nih.gov/hmm/current/
   # more information for Protein family models maintained by NCBI: https://www.ncbi.nlm.nih.gov/protfam/

biosynth_KO_df = pd.read_excel('hmm_spreadsheets/corrHMMs_biosynth.xlsx', sheet_name='KOs')
#ko_list = ko_list.rename(columns={'knum':'KO'})
#ko_df = pd.merge(biosynth_KO_df, ko_list,
#                 how='left', on='KO'
#                )
#ko_df.to_csv("python-output-df/20250513_biosynth_ko_df.csv")
print("biosynth KO count:\t" + str(len(biosynth_KO_df.KO)))

biosynth_hex_df = pd.read_excel('hmm_spreadsheets/corrHMMs_biosynth.xlsx', sheet_name='hex_codes')
biosynth_hex_df = pd.merge(biosynth_KO_df,biosynth_hex_df, how='left', on='biosynth_stage')

dep_hmm_df = pd.read_excel('hmm_spreadsheets/corrHMMs_dep.xlsx', sheet_name='hmms')

dep_hmm_details=pd.read_excel('hmm_spreadsheets/corrHMMs_dep.xlsx', sheet_name='hmm_details')
print("total dep hmm count:\t" + str(len(dep_hmm_details)))



### gtdb r226
   # these files are all accessible via https://gtdb.ecogenomic.org/downloads

# metadata files
path = "../../../gtdb_downloads/r226/ar53_metadata_r226.tsv"
ar53metadata_r226 = pd.read_csv(path, sep='\t')
ar53metadata_r226['accession']=ar53metadata_r226['accession'].str[3:]

# getting only gtdb representative genomes
gtdbrep_r226 = ar53metadata_r226[ar53metadata_r226['gtdb_representative']=='t']

# taxonomy files
path = "../../../gtdb_downloads/r226/ar53_taxonomy_r226.tsv"
ar53tax_r226 = pd.read_csv(path, sep='\t', header=None)
ar53tax_r226[list('dpcofgs')] = ar53tax_r226[1].str.split(';', expand=True)
ar53tax_r226 = ar53tax_r226.rename(columns={0:'accession', 1:'gtdb_taxonomy'})

# appending taxonomy to rep df
gtdbrep = pd.merge(gtdbrep_r226, ar53tax_r226, how='left', on='accession', suffixes=('', '_y'))
gtdbrep.drop(gtdbrep.filter(regex='_y$').columns, axis=1, inplace=True)
#gtdbrep['accession'] = gtdbrep['accession'].str[3:]
gtdbrep[list('dpcofgs')] = gtdbrep['gtdb_taxonomy'].str.split(';', expand=True)
print(str(len(gtdbrep))+"\tgenomes")



### hmmer output processing f(x)'s
def tblout(hmm, accession, tblout_path):
    # function pulls data from hmmsearch tbl output and constructs a dataframe
    # input variables:
        # hmm - hmm used to query genome
        # accession - genome accession (or fasta file name)
        # tblout_path - appropriate hmmsearch_output/ path
    if len(accession) > 15:
        accession = accession[3:]
    file = tblout_path + hmm + '/' + accession + "_tbl.out"

    # https://biopython.org/docs/1.75/api/Bio.SearchIO.HmmerIO.html
    attribs = ['accession','id','description','bias','bitscore','evalue']
    # available attribs = ['accession', 'bias', 'bitscore', 'description', 'cluster_num', 
                        #  'domain_exp_num', 'domain_included_num', 'domain_obs_num', 
                        #  'domain_reported_num', 'env_num', 'evalue', 'id', 'overlap_num', 'region_num']
    hits = defaultdict(list)
    with open(file) as handle:
        for queryresult in SearchIO.parse(handle, 'hmmer3-tab'):
            #print(queryresult.id) # should return the name of the HMM used in the search
            for hit in queryresult.hits:
                for attrib in attribs:
                    hits[attrib].append(getattr(hit, attrib))
    df = pd.DataFrame.from_dict(hits)
    
    # calculate logevals
    def logeval(e):
        if np.isnan(e):
            return np.nan
        elif e == 0:
            return -np.inf
        else:
            return np.log10(e)
            
    if len(df) == 0:
        return df # if there are no hits, df of size 0
    else:
        df['accession']=accession
        df['hmm']=hmm
        df['logeval'] = df['evalue'].apply(logeval)
        
        if hmm[0] == "K": # thresholds set by KEGG
            thrsh = ko_list[ko_list['knum']==hmm]['threshold'].iloc[0]
            if thrsh == "-":
                df['threshold']=np.nan
                df['pass_thrsh']=np.nan
            else:
                df['threshold']=float(thrsh)
                df['pass_thrsh']=df.bitscore >= df.threshold
        elif hmm[0] == "P": # using trusted cutoff1
            with pyhmmer.plan7.HMMFile("../../hmms/pfams/profiles/"+hmm+".hmm") as hmm_file:
                HMM = hmm_file.read()
            df['threshold']=HMM.cutoffs.trusted1
            df['pass_thrsh']=df.bitscore >= df.threshold # using trusted cutoff1
        elif hmm[0] == "N" or hmm[0] == "T":
            with pyhmmer.plan7.HMMFile("../../hmms/PGAP/profiles/"+hmm+".hmm") as hmm_file:
                HMM = hmm_file.read()
            df['threshold']=HMM.cutoffs.trusted1
            df['pass_thrsh']=df.bitscore >= df.threshold # using trusted cutoff1
        else:
            return print("hmm type error")
        
        return df[['accession','hmm','id','description','bias',
                   'evalue','logeval','bitscore','threshold','pass_thrsh']]

def longhits(hmm_list, acc_list, tblout_path):
    longhits = defaultdict(list)
    
    for acc in acc_list:
        for hmm in hmm_list:
            #longhits['accession'].append(acc)
            tbl = tblout(hmm, acc, tblout_path)
            if len(tbl) == 0:
                continue
            for i in tbl.index:
                for col in tbl.columns:
                    longhits[col].append(tbl[col][i])
                if i == 0:
                    longhits['top'].append(True)
                else:
                    longhits['top'].append(False)
    df = pd.DataFrame.from_dict(longhits)
    return df

def tophits(acc_list, hmm_list, tblout_path):
    # acc_list should be a list of genome accessions
    # hmm_list should be a list of HMMs

    tophits = defaultdict(list)
    
    attribs = ['id','description','bias','evalue',
               'logeval','bitscore','threshold','pass_thrsh']
    
    for acc in acc_list:
        tophits['accession'].append(acc)
        for hmm in hmm_list:
            tbl = tblout(hmm, acc, tblout_path)
            tophits[hmm + "_" + 'hitcount'].append(len(tbl))
            if len(tbl) > 0:
                tophit = tbl.iloc[0]
                for attr in attribs:
                    tophits[hmm + "_" + attr].append(tophit[attr])
            else:
                for attr in attribs:
                    tophits[hmm + "_" + attr].append(float("nan"))
    df = pd.DataFrame.from_dict(tophits)
    return df#.T



# example:
### binding
now = datetime.datetime.now()
print(now)
lst=['B12 binding']
print(lst)

hmm_list=list(dep_hmm_details[dep_hmm_details['hmm_cat'].isin(lst)].hmm)
print(hmm_list)
print("# hmms:\t"+str(len(hmm_list)))
acc_list=gtdbrep.accession
tblout_path="../../../gtdb_downloads/r226/protein_faa_reps/hmmsearch_output/"

now = datetime.datetime.now()
print(now)
print("processing longhits")
longhits_binding = longhits(hmm_list, acc_list, tblout_path)
now = datetime.datetime.now()
print(now)
print("saving longhits")
longhits_binding.to_csv('longhits_binding.csv')

now = datetime.datetime.now()
print(now)
print("processing tophits")
tophits_binding = tophits(acc_list, hmm_list, tblout_path)
now = datetime.datetime.now()
print(now)
print("saving tophits")
tophits_binding.to_excel('tophits_binding.xlsx')