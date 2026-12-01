import os
import random
from collections import defaultdict
from typing import Any

import pandas as pd


#Instructions for use
##This was made for popcluster outputs, so file organization is a little weird
##All .dat files should be within a folder (folder 2). Folder 2 should be within another folder (folder 1)
##Folder 1 goes in "file_path"
##Copy and paste the path to the file to save .raw data to at "save_path"
##Set number of desired replicates (per sample size per population) at "REPLICATES"
##Set desired sample sizes (as number of individuals per population) in a list at "SAMPLE"
####Eg. if you want to sample, 10, 20 and 30 individuals from each pop in the sim, set "SAMPLE" to [10,20,30]

#File naming convention: Files in desired path should be labelled as: popIdentifier_replicateNumber.dat
###Pop identifier is just a number so that you may differentiate between sims later.
###Replicate number is the number for the population replicate
####Eg. my second replicate of my first simulated pop is named "1_2.dat". All samples saved from this population will be saved with 1 as the first
####number in the save file (following path name).

#File saving info
##Files will save with names in the format: _popIdentifier_PopReplicate_NumberOfPops_numberOfIndsPerPop_sampleNumber_ReplicateNumber_.raw (eg. 1_10_3_100_.raw)
##Eg. My seventh replicate of my first simulated pop (named 1_1.dat) has 100 individuals per population
##and 2 populations. I sampled for 5 individuals per population the file for the third replicate would save as:
####"/Users/caseyriess/Desktop/Data/Raw_Data/_1_7_2_100_5_3_.raw"
##I used underscores to allow easy splitting of data later (to save info to a df in R).


##Casey Riess: caseyriess1@gmail.com


file_path = ""
save_path = ""


SAMPLE = [] #Number of individuals to sample for each pop (is a list, can set multiple numbers eg. [1,5,10])
REPLICATES = 1 #10 #Number of replicates per random sampling per population.
NUMBER_SNPs = [] #the number of snps to sample
#---------------------------------------------
def list_files(_path: str) -> list:
    """
    Finds .dat files in specified directory, and returns a list of their names. Only returns files with .dat extension. 
    :param _path: Full string name for directory of where to find dat files
    :return: path_list: list of paths to all .dat files in specified directory
    """
    _path_list = []
    _file_list = os.listdir(_path)
    for folder in _file_list:
        folder_path = _path + "\\" + folder
        for file in os.listdir(folder_path):
            if file.endswith(".dat"):
                _path_list.append(str(folder_path+"\\"+file))
    return _path_list

def read_population(_file) -> tuple[list[list], Any]:
    """
    Reads population information from .dat file
    :param _file: The dat file to read population information from
    :return _grouped_list: The population in .dat format, as list of lists[[(P1_1\n, 220112122....)]..... PN_N\n, 1120121\n)]]
        The populations are split into different lists (pop1 is in first list, pop2 in second list)
    :return number: the identifying number for the population (should be the file name)
    """
    with open(_file, encoding = "utf-8") as dat:
        _pop = dat.readlines()
        _pop = list(zip(_pop[::2], _pop[1::2]))

        grouped = defaultdict(list)
        filename = os.path.basename(_file) 
        identifier = filename.strip("_").replace(".dat", "")
        for item in _pop:
            key = item[0][1]
            grouped[key].append(item)

        _grouped_list = list(grouped.values())

    return _grouped_list, identifier       
        
    


def count_population(pop):
    """
    Counts the number of populations and individuals (per pop) in the data
    :param pop: The data to count for
    :return npop: number of populations in data
    :return nind: number of individuals (per pop) in the data
    """
    nPop = len(pop)
    nInd = len(pop[0])
    return nPop, nInd

def subsample_population(pop, number) -> list:
    """
    Samples individuals from populations. Sample REPLICATES times for each value in SAMPLE list.
    Each population within the file is sampled randomly (if SAMPLE = 10, each pop has 10 individuals randomly selected)
    :param pop: Grouped Population to subsample from
    :param number: Number of individuals to subsample
    :return _sampled_list: Sampled individuals from each population in nested list (nested by pop), data as tuples
    """
    _sampled_list = []
    for p in pop:
        _sampled_list.append(random.sample(p, number))
    return _sampled_list


              

def format_data(pop: list, n_snp) -> list:
    """
    Formats the data in .dat format to list of lists in .raw format
    :param pop: Subsampled populations to format
    :return: _data: List of lists formatted data (no grouping by pop)
    """
    PAT_DEFAULT = MAT_DEFAULT = SEX_DEFAULT = 0
    PHENOTYPE_DEFAULT = -9
    
    snp_count = len(pop[0][0][1]) - 1
    i_sample_snp = random.sample(range(snp_count), n_snp)
    
    total_data = []
    for p in pop:
        for i in p:
            population = ((i[0].split('_'))[0])[1]
            individual = (i[0].split('_'))[1]
            individual_data = [int(population), int(individual), PAT_DEFAULT, MAT_DEFAULT, SEX_DEFAULT, PHENOTYPE_DEFAULT]

            unsampled_snp = list(i[1][0:-1])
            
 
            for i in i_sample_snp:
                individual_data.append(int(unsampled_snp[i]))

            total_data.append(individual_data)
    return total_data

def make_df(data:list, nsnp:int):
    """
    Formats list data into a table (list of lists), with headers
    :param data: data to format (sampled and formatted in raw structure as list)
    :return table: table of formatted data
    """
    headers = ["FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE"]

    x = 0
    for snp in data [0][6:]: #Add snp names to headers
        x += 1
        snp_name = "SNP"+str(x)
        headers.append(snp_name)  
        
    df = pd.DataFrame(data, columns = headers)
    
          
    return df




def name_to_raw (save_path, identifier, sample, replicate, nPop, nInd, SNP):
    """
    Converts .dat file to .raw (in name only). Adds sampling and replicate info
    Naming convention: _popIdentifier_NumberOfPops_numberOfIndsPerPop_sampleNumber_ReplicateNumber_.raw (eg. _1_10_3_100_.raw)
    :param save_path: The path of the folder to save the file to
    identifier: the pop number from the original file (should be the file name)
    sample: the number of inds sampled per pop
    nPop: the number of populations in the data
    nInd: the number of individuals in the data
    :return: renamed file (.dat->.raw)
    """
    folder_path = save_path +"\\"+ str(SNP) + "_snps"
    file_path = save_path +"\\"+ str(SNP) + "_snps" + "\\_" + identifier +"_"+ str(nPop)+'_' +str(nInd) + '_'+str(sample)+"_"+str(replicate)+'_.raw'
    return folder_path, file_path

def save_data(data, file, folder):
    """
    Saves data to specified path
    :param data: Data to save (data frame)
    :param path: Path to save to
    :return saved: Path to saved data
    """
    os.makedirs(folder, exist_ok=True, mode = 0o777)
    data.to_csv(file, sep=" ", index=False)
    saved = ("Data saved to " + file)

    return saved

def main():
    path_list = list_files(file_path)
    i = 0
    for dat_path in path_list:
        grouped_population, pop_identifier_replicate = read_population(dat_path)
        pop_number, individual_number = count_population(grouped_population)
        
        for SNP in NUMBER_SNPs:
            for rep in range(1,REPLICATES+1):
                for sample_number in SAMPLE:
                    i+=1
                    print(i, "/", len(path_list)*len(SAMPLE)*REPLICATES*len(NUMBER_SNPs))
                    subsampled_list = subsample_population(grouped_population, sample_number)
                    formatted_data = format_data(subsampled_list, SNP)
                    data_frame = make_df(formatted_data, SNP)
                    folder_path, full_path = name_to_raw(save_path, pop_identifier_replicate,
                                                         sample_number, rep,  pop_number, individual_number, SNP)
                    success_phrase = save_data(data_frame, full_path, folder_path)
                    print(success_phrase)



if __name__ == "__main__":
    main()
