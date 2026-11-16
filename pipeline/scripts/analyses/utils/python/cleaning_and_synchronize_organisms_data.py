import sys
import pandas as pd
import argparse
import json
import os
import subprocess
from pathlib import Path


def load_json(file_path):
    with open(file_path, "r") as file:
        return json.load(file)


# Create a dico from the file assembly_summary_genbank.mod.txt
def get_dico(data):        
    dico = {}
    for line in data:
        accession = line[0]
        if (accession == "na") or  (str(accession) == "nan") :
            continue
        if accession in dico:
            sys.exit("ERROR REDUDANNY ENTRY IN NCBI assembly summary file [" + str(accession)+"]")
        else :
            dico[accession] = line
    return dico 


def write_json(liste_acc, js_file_name) :
    print("Write json file "+js_file_name)
    with open(js_file_name, "w") as file:
        data = {
        "storagetype": "irods",
        "assembly_list" : liste_acc
        }
        json.dump(data, file, indent=4)

def get_organims_data_array(file):
    print("Load organism description data ["+ file+"]...")
    df = pd.read_csv(file, sep='\t', header=0,dtype={'Taxid': "str"})
    print("Transform into array ...")
    #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL
    data_array = df[['Species Name','Taxid','Assembly Accession','Existing Annotation','Existing Protein Sequence','URL']].to_numpy()    
    print("Ok.")
    return data_array

def check_dico(dico):
    print("Analysing data...")
    accessions = dico.keys()
    s = set()
    dup = []
    for n in accessions:
        if n in s:
            dup.append(n)
        else:
            s.add(n)
    uniques_ac = list(set(accessions).difference(set(dup)))
    print("Duplicated accession number :"+str(len(dup)))

def select_by_genome_file_name(lines,contenu,info):
    #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL
    selected = []
    to_be_updated =[]
    excluded = []
    print(info)
    name_in_assembly_summary = "undefined" # Le ,om du fichier fasta dans le fichier assembly_summary
    if len(info) == 6 :
        #tab_ncbi = df_ncbi[['assembly_accession', 'organism_name','taxid','asm_name','ftp_path','annotation_name']].to_numpy()
        print("assembly_summary : accession = "+info[0])
        print("assembly_summary : species = "+info[1])
        print("assembly_summary : taxid = "+str(info[2]))
        print("assembly_summary : asm_name = "+str(info[3]))
        print("assembly_summary : ftp_path = "+str(info[4]))
        print("assembly_summary : annotation_name = "+str(info[5]))        
        # Le prefeix est le numero d'accession ie le 3eme champs, ici dans la premire ligne
        name_in_assembly_summary = lines[0][2]+"_"+info[3]
    else :
        print("The accession  is not found in assembly_summary")
    for line in lines:
                # check coherence of the file name in data_organisms and file the irods filename
                genome_file = "undefined"
                if str(line[5]) == "nan" :
                    print("SELECT WARNING :file_name in organisms_data is undefined")
                else :
                    genome_file = line[5].split("/").pop()
                print("Chek if the irods name ["+contenu+"] is identical to the name in organism_data file ["+genome_file+"]")    
                if genome_file == contenu :
                    print("TRUE")
                    # genome name in organisms_data is the same than henome filename in irods   : OK
                    selected.append(line)
                else :
                    print("FALSE")
                    # genome name in organisms_data is different than genome filename in irods
                    # Check if the genome name in organisms_data is the same that in assembbly
                    # If yes, it means that the genome bust me updated, ie needs a new irods file
                    print("Then chek  if  the name in organism_data file ["+ genome_file + "] is identical to the name in assembly_summary [" + name_in_assembly_summary +"]")
                    if genome_file == name_in_assembly_summary :
                        print('YES, THIS HAS BE TO BE UPDATED')
                        to_be_updated.append(line)
                    else :
                        print("NO, THIS HAS TO BE EXCLUDED")
                        excluded.append(line)
                
            
    return(selected,to_be_updated, excluded)

def select_by_assembly_info(lines,info,index_line,index_info):
    selected = []
    excluded = []
    print("Assembly info = "+str(info))
    valeur_assembly = str(info[index_info])
    if len(info) == 6 :
        for line in lines:
            print("Compare "+ str(line[index_line])+" with "+  valeur_assembly )
            if str(line[index_line]) == valeur_assembly :
                print("TRUE")
                selected.append(line)
            else :
                excluded.append(line)
                
    if len(selected) == 0 :
        print("Keep all,becaus I was unable to match any duplicated with the assmbly value "+valeur_assembly)
        return(lines,[])
    else :        
        return(selected,excluded)

def select_by_annotation_status(lines):
    #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL
    selected = []
    excluded = []
    annoted = False
    for line in lines:
            if line[4]:
                annoted = True
                print(str(line[4]))
    print("Annoted = "+str(annoted))
    if annoted :
        selected = []
        for line in lines:
            if line[4]:
                selected.append(line)
            else :
                excluded.append(line)
        return(selected,excluded)
    else :
        return (lines,excluded)



def check_tab(data):
    # Plusieurs choses a faire :
    # 1: verifier la coherence entre ce qui est indiqué dans origamis_data et ce qu'il y a sur le serveur
    #   1.1 : est que les données sont présentes
    #   1.2 : est ce que le nom du fichier fasta du genome et le meme que cemlui sur le serveur
    #   1.3 : est ce que le fichier est bien present dans irods
    #   1.4 : si il n'y a pas d'annotation, celle ci ne devait pas etre presente : proposer de l'effacer
    #   1.5 : si il y des annotion, celles-ci doivent etre présentes et ne pas contenir un txte du type NP PRTOTEIN ou autre. 
    #           Proposer un telechargement si les annotations sont manquantes
    #
    # Normalement tout devrait etre correct apres un collecte de départ. Cel se complique quand on 
    # fait de nouvelles collectes.
    # 2: gerer la duplication
    #   les duplication sont principalement liées à une mise à jour, une nouvelle collecte.
    #  Verifier les poits suivants, dans cet ordre, en eleminant peu a pau les redondances
    #    2.1 :  le nom du fichier fasta du genome est t il le meme pour les dupliques.
    #       Si oui, rian a faire 
    #       Si non, cela signifiqe q'une des ligne est obsolete ou pas encore synchrpisée avec le seveur
    #       On compare avec ce qu'il y a dans le fichier assembly.  
    #           Si le nom est le meme que celui dur serveur, cela veut dire que l'accession qui presente
    #               le meme nom que le seveur est a jour, on peut virer l'autre
    #           Si le nom n'est le meme que celui du serveur, cela veut dire que l'accession qui presente
    #               le meme nom que le serveur n'est pas a jour
    #           Dans ce cas la, On ecrit deux fichier:
    #               - un ou on vire les ligne ou le nom de fichier est diffent de cemlui du serveur, 
    #               On ecrit le fichier json correpsondant destiné a collecter les génomes
    #               - un pu on garde les lignes ou le  nom de fichier est le meme qui celui d'assembly,
    #           On utilie le prumier fichier qui si on veut synchroniser avec le serveur, le deuxieme si on beut mettre a jour
    #           On signalant qu'une nouvelle version est disponible, avec potentiellemnt des annotations mais il
    #           Il fauda alors supprimier les données du server et telecharger a nouveau.
    #           Que faire des analyses? Copier dans une archive
    #
    #     2.2 :  Si le champs annotation est True , et que les annotation sont présentes dans le seveur
    #              (verifier que le fichier n'est pas bidon), on garde la ligne, on vire les autres
    #
    #     2.3 
    #    

    # missing_file_json = "missing_on_server.json"
    # to_be_updated_file_json = "to_be_updated.json"


    print("Analysing data...")
    # Create a dico accession -> list of lines
    #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL

    dico = {}
    for line in data:
        accession = line[2]
        if accession in dico:
            dico[accession].append(line)
        else :
            dico[accession] = []            
            dico[accession].append(line)

    # Create the list of duplicated assemblies         
    accessions = dico.keys()
    duplicated_ac = []
    duplicated_ac_unsolved = []
    missing_on_server_ac = []
    total_to_be_updated_lines = []
    to_be_updated_ac = []
    total_selected_lines = []
    total_unsolved_lines = []
    total_excluded_lines = []
    total_missing_lines = []
    for accession in accessions:
        if len(dico[accession]) > 1 :
            duplicated_ac.append(accession)
    

    print("Nb of duplicated accessions :"+str(len(duplicated_ac)))
    with  open("organisms_data.status", 'w') as writer:
        # Analyse duplicated accession in order to select one
        writer.write("Duplicated accession number :"+str(len(duplicated_ac))+"\n")
        writer.write("=============================\n")
        for accession in duplicated_ac:
            print("\n\n\nPROCESING "+accession)
            # Get the info from the NCBI
            info_ncbi = []
            if accession in dico_ncbi:
                info_ncbi = dico_ncbi[accession]
            else :
                if accession in dico_ncbi_2:
                    info_ncbi = dico_ncbi_2[accession]
            if len(info_ncbi) !=6 :
                print("WARNING The accession ["+accession+"] is not found in assembly_summary")
            # Get the info from oganisms_data file 
            lines = dico[accession]
            unsolved_lines = lines
            writer.write("\n\n"+accession+" : "+str(len(lines))+"\n")
            writer.write("========================\n")
            for line in lines:
                print(str(line))

            # Get the path to irods file
            stored_data = pathGTDriftData + "genome_assembly/"+accession+"/genome_seq/genomic.fna.path"
            p = Path(stored_data)
            contenu = "none"
            if p.is_file():
                with open(stored_data, 'r', encoding='utf-8') as f:
                    contenu = f.read().rstrip('\n')
                    contenu = contenu.replace("_genomic.fna","")
            else :
                writer.write("WARNING ["+ accession  +"] is not on the server\n")
                print("WARNING ["+ accession  +"] is not on the server")
                missing_on_server_ac.append(accession)
                total_missing_lines = total_missing_lines + lines 
                continue
            print("Irods file name = "+contenu)
            # Select list for which genome filename in organism_data is the same than the irods one
            print("Selection on irods name")
            ( selected_lines, to_be_updated_lines, excluded_lines ) = select_by_genome_file_name(lines,contenu,info_ncbi)
            total_to_be_updated_lines = total_to_be_updated_lines + to_be_updated_lines
            total_excluded_lines = total_excluded_lines + excluded_lines
            print("Nb of selected :"+str(len(selected_lines)))
            print("Nb of updated :"+str(len(to_be_updated_lines)))
            print("Nb of excluded :"+str(len(excluded_lines)))
            if len(to_be_updated_lines) > 0 :
                to_be_updated_ac.append(accession)

            if len(selected_lines) == 0:
                print("None are correct")

            if len(selected_lines) == 1:
                print("I was able to select")

            if len(selected_lines) >= 2:
                print("I was unable to select among genome name, select by annoted or not ")
                (selected_lines, excluded_lines)  = select_by_annotation_status(selected_lines)
                total_excluded_lines = total_excluded_lines + excluded_lines
            
            print("Nb of selected :"+str(len(selected_lines)))
            if len(selected_lines) >= 2:
                print("Unable to select among annotation status, select by taxid ")
                (selected_lines, excluded_lines)  = select_by_assembly_info(lines,info_ncbi,1,2)
                total_excluded_lines = total_excluded_lines + excluded_lines

            print("Nb of selected :"+str(len(selected_lines)))
            if len(selected_lines) >= 2:
                print("Unable to select among taxid, select by species ")
                (selected_lines, excluded_lines)  = select_by_assembly_info(lines,info_ncbi,0,1)
                total_excluded_lines = total_excluded_lines + excluded_lines
            
            print("Nb of selected :"+str(len(selected_lines)))
            if len(selected_lines) >= 2:
                print("I choose the last")
                last_line  = selected_lines.pop()
                total_excluded_lines = total_excluded_lines + selected_lines
                selected_lines = [last_line]
            total_selected_lines = total_selected_lines + selected_lines
            if len(selected_lines) == 0:
                print("None are correct")
                duplicated_ac_unsolved.append(accession)
                total_unsolved_lines = total_unsolved_lines + unsolved_lines
        print("End of analysis")
        print("===============")
      
        pd.DataFrame(total_to_be_updated_lines).to_csv("to_be_updated.csv",na_rep="None",sep='\t', header=False, index=False)
        pd.DataFrame(total_selected_lines).to_csv("selected.csv",na_rep="None",sep='\t', header=False, index=False)
        pd.DataFrame(total_unsolved_lines).to_csv("unsolved.csv",na_rep="None",sep='\t', header=False, index=False)
        pd.DataFrame(total_excluded_lines).to_csv("excluded.csv",na_rep="None",sep='\t', header=False, index=False)
        pd.DataFrame(total_missing_lines).to_csv("missing.csv",na_rep="None",sep='\t', header=False, index=False)
        write_json(missing_on_server_ac,missing_file_json)
        write_json(to_be_updated_ac,to_be_updated_file_json)

        unique_lines = []
        uniques_ac = list(set(accessions).difference(set(duplicated_ac)))
        for accession in uniques_ac:
            unique_lines  = unique_lines + dico[accession]
        pd.DataFrame(unique_lines).to_csv("unique.csv",na_rep="None",sep='\t',index=False, header = ['Species Name','Taxid','Assembly Accession','Existing Annotation','Existing Protein Sequence','URL'])

        print("Number of accessions missing on server "+str(len(missing_on_server_ac)))     
        print("Number of accessions to be updated "+str(len(to_be_updated_ac)))   
        print("Number of accessions for which no selection was possible "+str(len(duplicated_ac_unsolved))) 
        print("")
        print('Configuration files  for the collevtion_genome.smk and collection_annotations.smk pipelines')
        print("Configuration file for the dowload of  missing data (if still exists in NCBI) : "+missing_file_json)
        print("Configuration file for the dowload of  data  to be updated: "+to_be_updated_file_json)
        print("")
        print("Patch files which will create a  new organims_data file:") 
        print(" - unique.csv : non duplicated data. ")
        print(" - selected.csv : selected data among duplicated : to be concatenated with unique.csv")
        print(" - missing.csv : missing data : to be concatenated once missing data have been downloaded (if  still exist in NCBI).")
        print(" - unsolved.csv : unsolved duplicated data  because the irods file name is wrong. If accession is not  to be updated, to be edited then concatenated. ")
        print(" - to_be_updated.csv : data which should beupdated : concatenate with/replace in unique.csv once obsolete data have been downloaded")


def merge_tab(data,data_merge):
    # Merge 2 data et, if an assembly is duplicated, the assembly in the fiel to merge is selected.
    # If the url is different, the assembly is added to the assmbly to updtae.

    print("Analysing data...")

    # Create a dico accession -> list of lines
    #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL

    dico = {}
    for line in data:
        accession = line[2]
        if accession in dico:
            dico[accession].append(line)
        else :
            dico[accession] = []            
            dico[accession].append(line)
    
    # Create the list of duplicated assemblies         
    accessions = dico.keys()
    duplicated_ac = []
    for accession in accessions:
        if len(dico[accession]) > 1 :
            duplicated_ac.append(accession)
    if len(duplicated_ac) > 0 :
        print("There is duplicated data in original organism file, please remove it")
        print(duplicated_ac)
        sys.exit(1)


    dico_merge = {}
    for line in data_merge:
        accession = line[2]
        if accession in dico_merge:
            dico_merge[accession].append(line)
        else :
            dico_merge[accession] = []            
            dico_merge[accession].append(line)
    
    # Create the list of duplicated assemblies         
    accessions_merge = dico_merge.keys()
    duplicated_ac = []
    for accession in accessions_merge:
        if len(dico_merge[accession]) > 1 :
            duplicated_ac.append(accession)
    if len(duplicated_ac) > 0 :
        print("There is duplicated data in organism file to merge, please remove it")
        print(duplicated_ac)
        sys.exit(1)

    duplicated_ac = []
    not_found_in_summary_ac = []
    to_be_updated_ac = []
    to_be_updated_annot_ac = []
    new_ac = []
    new_annot_ac = []
    new_lines = []
    updated_lines = []
    for accession in accessions_merge:
        if accession in dico :
            # print("Entry ["+ accession + "] is duplicated")
            duplicated_ac.append(accession)
            # # Get the path to irods file
            # stored_data = pathGTDriftData + "genome_assembly/"+accession+"/genome_seq/genomic.fna.path"
            # p = Path(stored_data)
            # contenu = "none"
            # if p.is_file():
            #     with open(stored_data, 'r', encoding='utf-8') as f:
            #         contenu = f.read().rstrip('\n')
            #         contenu = contenu.replace("_genomic.fna","")
            # else :
            #     print("WARNING ["+ accession  +"] is not on the server")
            #     continue
            # # Get the info from the NCBI
            # info_ncbi = []
            # if accession in dico_ncbi:
            #     info_ncbi = dico_ncbi[accession]
            # else :
            #     if accession in dico_ncbi_2:
            #         info_ncbi = dico_ncbi_2[accession]    
            
            # if len(info_ncbi) !=6 :
            #     print("WARNING The accession ["+accession+"] is not found in assembly_summary")
            #     not_found_in_summary_ac.append(accession)
            line = dico[accession]
            line_merge = dico_merge[accession]
            updated_lines = updated_lines + dico_merge[accession]
            if line[0][5] != line_merge[0][5]:
                to_be_updated_ac.append(accession)
            if line[0][4] != line_merge[0][4]:
                to_be_updated_annot_ac.append(accession)               

        
        else :
            # print("Entry ["+ accession + "] is new")            
            # info_ncbi = []
            # if accession in dico_ncbi:
            #     info_ncbi = dico_ncbi[accession]
            # else :
            #     if accession in dico_ncbi_2:
            #         info_ncbi = dico_ncbi_2[accession]
            # if len(info_ncbi) !=6 :
            #     print("WARNING The accession ["+accession+"] is not found in assembly_summary")
            new_lines = new_lines + dico_merge[accession]
            new_ac.append(accession)
            line_merge = dico_merge[accession]
            if line_merge[0][4] == True:
                new_annot_ac.append(accession)  

    old_ac = []
    old_lines = []
    for accession in accessions:
        if not accession in dico_merge :
            old_ac.append(accession)
            old_lines = old_lines + dico[accession]
    print("New : "+str(len(new_ac)))
    print("Old : "+str(len(old_ac)))    
    print("Duplicated : "+str(len(duplicated_ac)))   
    print("To be updated : "+str(len(to_be_updated_ac)))    
    print("To be updated (annotations): "+str(len(to_be_updated_annot_ac)))     
    pd.DataFrame(new_lines).to_csv("new_organisms_data.csv",na_rep="None",sep='\t',index=False, header = False)
    pd.DataFrame(old_lines).to_csv("old_organisms_data.csv",na_rep="None",sep='\t',index=False, header = ['Species Name','Taxid','Assembly Accession','Existing Annotation','Existing Protein Sequence','URL'])
    pd.DataFrame(updated_lines).to_csv("updated_organisms_data.csv",na_rep="None",sep='\t',index=False, header = False)

    write_json(to_be_updated_ac,to_be_updated_file_json)
    write_json(to_be_updated_annot_ac,to_be_downloaded_annot_file_json)
    write_json(new_ac,to_be_downloaded_file_json)
    write_json(new_annot_ac,to_be_downloaded_annot_file_json)
    print("Please")
    print("\t- concatenate old_organisms_data.csv, new_organisms_data.csv and updated_organisms_data.csv into a new organisms_data file")
    print("\t- updated assemblies : force the download the genomes sequence and the annotations using " + to_be_updated_file_json + " and " + to_be_updated_annot_file_json)
    print("\t- new assemblies : download the genomes sequence and the annotations using " + to_be_downloaded_file_json + " and " + to_be_downloaded_annot_file_json)
    



def check_server_tab(accessions):
    print("Check irods...")

    missing_on_server_ac = []
    for accession in accessions:
        # Get the path to irods file
        stored_data = pathGTDriftData + "genome_assembly/"+accession+"/genome_seq/genomic.fna.path"
        p = Path(stored_data)
        contenu = "none"
        if p.is_file():
            with open(stored_data, 'r', encoding='utf-8') as f:
                contenu = f.read().rstrip('\n')
                contenu = contenu.replace("_genomic.fna","")

        else :
            print("WARNING ["+ accession  +"] is not on the server")
            missing_on_server_ac.append(accession)
    print("Number of missing assemblies on server " + str(len(missing_on_server_ac)))
    write_json(missing_on_server_ac,missing_file_json)
    print("Configuration file for the dowload of  missing data (if still exists in NCBI) : "+missing_file_json)


def check_organisms_data(accessions,data):  
    print("Check presence of assemblies in organisms_data file")  
    dico = {}
    # On suppose qu'il n'y a pas de deuplication dans organisms_data
    nb_ok =0
    nb_missing = 0
    missing_on_server_ac = []
    for line in data:
        accession = line[2]
        dico[accession] = line
    for accession in accessions:
        if accession in dico:
            nb_ok += 1 
        else :
            print(accession +": Missing in organisms_data")
            nb_missing += 1
            missing_on_server_ac.append(accession)
    print("Nb found :"+str(nb_ok))
    print("Nb missing :"+str(nb_missing))
    write_json(missing_on_server_ac,missing_file_json)
    print("Configuration file for generating new organisms_data file with get_list_from_accessions_new.smkn : "+missing_file_json)

# ===============================================================================
globals().update(load_json("../environment_path.json"))
missing_file_json = "missing_on_server.json"
to_be_updated_file_json = "to_be_updated.json" #  genome which must be updated
to_be_updated_annot_file_json = "to_be_updated_annot.json" #  annotations which must be updated
to_be_downloaded_file_json = "to_be_downloaded.json" #  new genome which must be dowloaded
to_be_downloaded_annot_file_json = "to_be_updated_annot.json" #  new annotations which must be downloaded
parser = argparse.ArgumentParser(description='')
parser.add_argument('-d', '--data', 
    type=str,
    required=False,
    help='Path of the current organism_data file (genome NCBI data). Default : '+pathGTDriftData+"organisms_data")
parser.add_argument('--check_duplication',
    action='store_true',
    help='Check for duplications in organisms_data file : generate  files which can be used to build the corrected organisms_data_file')
parser.add_argument('--check_server',
    action='store_true',
    help='Check that genomes in organisms_data (or in a list) file are  present on the server')
parser.add_argument('-m', '--merge', 
    type=str, 
    required=False,
    help='Merge a new organism_data file  with the current one :\
      generate  files (old, new and updated) which can be used to build the new organisms_data_file:')
parser.add_argument('--accession_list', 
    type=str, 
    required=False, 
    help='Chek if a list of accession (in a file) are present in the organisms_data_file. Create a list of missing accessions to be used to upate organisms_data and download files\
    if used with --check_server, check if accessions are on the server' )

args = parser.parse_args()
genomes_data_file = pathGTDriftData + "organisms_data"

# Specify the organisms_data file
if args.data :
    genomes_data_file = args.data

# Check  the presence on the server
if args.check_server :
    # Use a list
    if args.accession_list :
        print("Check "+args.accession_list)
        input_ac = []
        with open(args.accession_list, "r") as accfile:
            for accession in accfile.readlines():
                accession = accession.rstrip()
                input_ac.append(accession)
        accessions = input_ac
    # Use the organisms_data file
    else :
        # print("Load organism description data ["+ genomes_data_file+"]...")
        # df = pd.read_csv(genomes_data_file, sep='\t', header=0,dtype={'Taxid': "str"})
        # print("Transform into array ...")
        # #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL
        # tab_data = df[['Species Name','Taxid','Assembly Accession','Existing Annotation','Existing Protein Sequence','URL']].to_numpy()    
        # print("Ok.")
        tab_data = get_organims_data_array(genomes_data_file)
        dico = {}
        for line in tab_data:
            accession = line[2]
            if accession in dico:
                dico[accession].append(line)
            else :
                dico[accession] = []            
                dico[accession].append(line)
        accessions = dico.keys()
    check_server_tab(accessions)
    sys.exit(0)

# Use a list of accessions, and check their presence in the organisms_data file (or on the sever) 
if args.accession_list :
    input_ac = []
    with open(args.accession_list, "r") as accfile:
        for accession in accfile.readlines():
            accession = accession.rstrip()
            input_ac.append(accession)
    # print("Load organism description data ["+ genomes_data_file+"]...")
    # df = pd.read_csv(genomes_data_file, sep='\t', header=0,dtype={'Taxid': "str"})
    # print("Transform into array ...")
    # #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL
    # tab_data = df[['Species Name','Taxid','Assembly Accession','Existing Annotation','Existing Protein Sequence','URL']].to_numpy()    
    # print("Ok.")
    tab_data = get_organims_data_array(genomes_data_file)
    check_organisms_data(input_ac,tab_data)
    sys.exit(0)


if args.check_duplication :
    # print("Load organism description data ["+ genomes_data_file+"]...")
    # df = pd.read_csv(genomes_data_file, sep='\t', header=0,dtype={'Taxid': "str"})
    # print("Transform into array ...")
    # #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL

    # tab_data = df[['Species Name','Taxid','Assembly Accession','Existing Annotation','Existing Protein Sequence','URL']].to_numpy()    
    # print("Ok.")

    tab_data = get_organims_data_array(genomes_data_file)
    print("Load NCBI data ...")
    df_ncbi =  pd.read_csv("assembly_summary_genbank.mod.txt", comment='#', sep='\t', header=0,low_memory=False)
    print("Ok.")

    print("Extract info form NCBI ...")
    tab_ncbi = df_ncbi[['assembly_accession', 'organism_name','taxid','asm_name','ftp_path','annotation_name']].to_numpy()
    tab_ncbi_2 = df_ncbi[['gbrs_paired_asm', 'organism_name','taxid','asm_name','ftp_path','annotation_name']].to_numpy()
    dico_ncbi = get_dico(tab_ncbi)
    dico_ncbi_2  = get_dico(tab_ncbi_2)
    print("Ok.")
    print("Check data...")
    # Analyse the full contents or an extract of the organisms_data file 
    check_tab(tab_data)

if args.merge :
    genomes_data_file_to_merge = args.merge
    # print("Load organism description data ["+ genomes_data_file+"]...")
    # df = pd.read_csv(genomes_data_file, sep='\t', header=0,dtype={'Taxid': "str"})
    # print("Transform into array ...")
    # #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL
    # tab_data = df[['Species Name','Taxid','Assembly Accession','Existing Annotation','Existing Protein Sequence','URL']].to_numpy()    
    # print("Ok.")

    tab_data = get_organims_data_array(genomes_data_file)
    tab_data_merge = get_organims_data_array(genomes_data_file_to_merge)

    # print("Load organism description data to merge ["+ genomes_data_file_to_merge+"]...")
    # df_merge = pd.read_csv(genomes_data_file_to_merge, sep='\t', header=0,dtype={'Taxid': "str"})
    # print("Transform into array ...")
    # #Species Name	Taxid	Assembly Accession	Existing Annotation	Existing Protein Sequence	URL
    # tab_data_merge = df_merge[['Species Name','Taxid','Assembly Accession','Existing Annotation','Existing Protein Sequence','URL']].to_numpy()    
    # print("Ok.")
    merge_tab(tab_data,tab_data_merge)