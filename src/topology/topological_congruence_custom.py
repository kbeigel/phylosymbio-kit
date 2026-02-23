#!/usr/bin/env python

# Andrew W. Brooks
# Vanderbilt Genetics Institute
# andrew.w.brooks(at)vanderbilt.edu
# ------------------------------------------------------------------------------
# Released under the MIT and Beerware Licenses
# Copyright (c) 2018 Andrew W. Brooks
# "MIT License" - Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated documentation files (the "Software"), to deal in the Software without restriction, including without limitation the rights to use, copy, modify, merge, publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons to whom the Software is furnished to do so, subject to the following conditions: The above copyright notice and this permission notice shall be included in all copies or substantial portions of the Software. The software is provided "as is", without warranty of any kind, express or implied, including but not limited to the warranties of merchantability, fitness for a particular purpose and noninfringement. In no event shall the authors or copyright holders be liable for any claim, damages or other liability, whether in an action of contract, tort or otherwise, arising from, out of or in connection with the software or the use or other dealings in the software.
# "Beerware License" - Andrew W. Brooks (2017) wrote this code. As long as you retain this notice and attribute my name, you can do whatever you want with this stuff. If we meet someday, and you think this stuff is worth it, you can buy me a beer in return.
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Modified for person/academic use
# Date: 2026-02-22
# Author: Katherine Beigel
# Modifications:
# 1. Accept command line arguments for input files
# 2. Check that input files exist. If not, sys.exit().
# 3. Construct subprocess commands with f-strings instead of str()
# 4. Change subprocess shell call to python for making Newick of all trees.
# ------------------------------------------------------------------------------

### IMPORT PACKAGES ###
import sys
import argparse
import os
import numpy as np
import pandas as pd
from ete3 import Tree
import random
import subprocess
import glob

random.seed(191919)  # Set Random Seed for Reproducibility

# Initialize parser
parser = argparse.ArgumentParser(description="Topological congruence")

# Add arguments
parser.add_argument('-H', '--host_name', type=str, help="Host name.", required=True)
parser.add_argument('-M', '--microbiome_name', type=str, help="Microbiome name.", required=True)
parser.add_argument('-n', '--num_random_trees', type=int, help="Number of random trees.", required=True)
parser.add_argument('-v', '--version', type=str, help="Project version.", required=True)

# Parse arguments
args = parser.parse_args()

if __name__ == '__main__':
# Set Random Seed for Reproducibility

    ##### USER INPUT #####################################################################
    projectName = args.host_name + '_' + args.microbiome_name

    ### INPUT/OUTPUT FOLDER ###
    inPath = 'output/' + args.version + '/protest/' + projectName + '/'
    outPath = 'output/' + args.version + '/topological_congruence/' + projectName

    ### PATH TO THE HOST TREE ###
    htPath = inPath + projectName + '__host__' + args.host_name + '_ML_tree.tre'

    ### PATH TO MICROBIOME DENDROGRAM (OR ALTERNATIVE TREE) ###
    mtPath = inPath + projectName + '__microbiome__' + args.host_name + '_UPGMA_tree.tre'

    ### PATH TO HOST-MICROBIOME ASSOCIATION (IDENTITY) MATRIX ###
    hmPath = inPath + projectName + '__host-microbiome_matrix.txt'

    ### NUMBER OF RANDOM TREES ###
    numRandom = args.num_random_trees
    ######################################################################################

    # Ensure the files and directories exist before running the command
    if not os.path.isfile(htPath):
        print(f"Error: Input file {htPath} does not exist.")
        sys.exit()
    if not os.path.isfile(mtPath):
        print(f"Error: Input file {mtPath} does not exist.")
        sys.exit()
    if not os.path.isfile(hmPath):
        print(f"Error: Input file {hmPath} does not exist.")
        sys.exit()

    ##### IMPORT AND CLEAN TREES #########################################################
    ### IMPORT HOST TREE ###
    htIn = Tree(htPath)

    ### IMPORT MICROBIOME TREE ###
    mtIn = Tree(mtPath)

    ### IMPORT ASSOCIATION MATRIX ###
    hmIn = pd.read_table(hmPath, sep='\t')
    print(hmIn)

    ### PRINT THE TREES ###
    print('\n --- HOST TREE --- ')
    print(htIn)
    print('\n --- MICROBIOME TREE --- ')
    print(mtIn)

    ### LIST TO STORE HOST LEAVES ###
    htLeafs = []
    mtLeafs = []

    ### LIST TO STORE NAMES FROM ASSOCIATION MATRIX ###
    hNames = list(hmIn['Unnamed: 0'])
    mNames = list(hmIn.columns[1:len(hmIn.columns)])
    hmNames = {}

    for row, name in enumerate(mNames):

        hmNames[name] = hNames[row]

    print(hmNames)
    ######################################################################################


    ### CHECK THAT TREES HAVE SAME NUMBER OF LEAVES ###
    ######################################################################################
    print('\n --- CHECKING TREES --- \n')
    if len(htIn) == len(mtIn):


        ### CHECK THAT HOST AND MICROBIOME TREES HAVE NAMES IN THE IDENTITY MATRIX ###
        print('\n --- CHECKING NAME ASSOCIATIONS --- \n')


        ### FOR EACH LEAF IN THE HOST TREE ###
        for leaf in htIn:


            ### STORE LEAF NAME ###
            htLeafs.append(leaf.name)


        ### FOR EACH LEAF IN THE MICROBIOME TREE ###
        for leaf in mtIn:


            # mtLeafs.append(leaf.name) # for debugging, to check names


            ### IF MICROBIOME LEAF NAME IS NOT IN LIST OF HOST LEAF NAMES ###
            if leaf.name not in htLeafs:


                ### PRINT ERROR MESSAGE ###
                print('ERROR - '+leaf.name+' Not Found in Microbiome Tree!')


                ### IF MICROBIOME LEAF NAME IS IN THE DICTIONARY OF MICROBIOME-HOST ASSOCIATIONS
                if leaf.name in hmNames:


                    ### STORE MICRBIOME LEAF NAME ###
                    oldmLeaf = leaf.name


                    ### UPDATE MICROBIOME LEAF NAME WITH ASSOCIATED HOST NAME ###
                    leaf.name = hmNames[leaf.name]


                    ### PRINT MESSAGE REGARDING NAME MATCHING ###
                    print('Using association matrix to match microbiome names with host names.')


                    ### PRINT UPDATE TO MICROBIOME LEAF NAME ###
                    print(oldmLeaf +' ---> '+leaf.name)


    ### IF NOT SAME NUMBER OF LEAVES PRINT ERROR ###
    else: print('ERROR - Host and Microbiome Tree Have Different Numbers of Nodes!')
    ######################################################################################


    ### MAKE A TEMPORARY FOLDER (TMP) ###
    ######################################################################################
    tmpPath = outPath + '/temp/'
    print(tmpPath)

    if not os.path.isdir(tmpPath):
        os.makedirs(tmpPath)
    ######################################################################################

    ### STORE MICROBIOME TREE WITH EDITED NODE NAMES ###
    ######################################################################################
    mtIn.write(outfile=tmpPath + 'mtTree.txt')


    mtPathTmp = tmpPath + 'mtTree.txt'
    ######################################################################################

    #### GENERATING RANDOM TREES ########################################################
    ######################################################################################
    ### PATH TO STORE RANDOM TREES ###
    rtPath = outPath + '/random_trees/'
    
    ### CREATE OUTPUT FOLDER ###
    if not os.path.isdir(rtPath): os.makedirs(rtPath)
    
    print('\n --- COMPUTING RANDOM TREES --- \n')
    
    ### FOR EACH RANDOM TREE ###
    for curRandom in np.arange(numRandom):
    
        ### INTITALIZE RANDOM TREE ###
        t = Tree()
    
        ### SHUFFLE LEAVES ###
        random.shuffle(htLeafs)
    
        ### POPULATE TREE ###
        t.populate(len(htIn), names_library=htLeafs)
    
        ### WRITE TREE ###
        t.write(outfile=rtPath+'/tree_'+str(curRandom)+'.newick')
    
    ### CONCATENATE THE RANDOM TREES INTO SINGLE FILE ###
    # subprocess.check_output(
    #     str(
    #         'for i in '+outPath+'/random_trees/*; do  cat $i >> '+outPath+'/random_trees.newick; done'
    #     ),
    #     shell=True
    # )

    with open(f"{outPath}/random_trees.newick", "wb") as outfile:
        for filename in glob.glob(f"{outPath}/random_trees/*"):
            with open(filename, "rb") as infile:
                outfile.write(infile.read())
    ######################################################################################

    ##### COMARE WITH TREECMP METHODS ####################################################
    ### FOR EACH TREECMP METHOD ###
    methods = {"rc":'Rooted Robinson-Foulds', "mc":'Rooted Matching Cluster', "ms":'Unrooted Matching Split', "rf":'Unrooted Robinson-Foulds'}


    for method in ["rc", "mc", "rf", "ms"]:


        ### MAKE COMPARISON FOLDER ###
        if not os.path.isdir(outPath+'/compare_'+method+'/'): os.makedirs(outPath+'/compare_'+method+'/')

        ### COMPARE HOST AND MICROBIOME TREE ###
        ######################################################################################
        # subprocess.check_output(
        # str('java -jar TreeCmp/bin/TreeCmp.jar -r '+htPath+
        #           ' -d '+method+' -i '+mtPathTmp+' -o '+outPath+'/compare_'+method+'/compare_ht_mt.txt -N'), shell=True)
        
        # Construct the command
        command = f'java -jar src/topology/topological_congruence/TreeCmp/bin/TreeCmp.jar -r {htPath} -d {method} -i {mtPathTmp} -o {outPath}/compare_{method}/compare_ht_mt.txt -N'

        # Print the command to debug
        print(f"Running command: {command}")

        # Run the command and capture output and error
        try:
            result = subprocess.check_output(command, shell=True, stderr=subprocess.PIPE, universal_newlines=True)
            print("Command output:", result)  # Print the output if the command is successful
        except subprocess.CalledProcessError as e:
            print(f"Error: {e}")
            print(f"Standard Output: {e.output}")
            print(f"Standard Error: {e.stderr}")
        ######################################################################################
        
        ### COMPARE HOST AND RANDOM TREES ###
        ######################################################################################
        # subprocess.check_output(str('java -jar TreeCmp/bin/TreeCmp.jar -r '+htPath+
        #           ' -d '+method+' -i '+outPath+'/random_trees.newick -o '+outPath+'/compare_'+method+'/compare_ht_random.txt -N'), shell=True)

        # Construct the command
        command = f'java -jar src/topology/topological_congruence/TreeCmp/bin/TreeCmp.jar -r {htPath} -d {method} -i {outPath}/random_trees.newick -o {outPath}/compare_{method}/compare_ht_random.txt -N'

        # Print the command to debug
        print(f"Running command: {command}")

        # Run the command and capture output and error
        try:
            result = subprocess.check_output(command, shell=True, stderr=subprocess.PIPE, universal_newlines=True)
            print("Command output:", result)  # Print the output if the command is successful
        except subprocess.CalledProcessError as e:
            print(f"Error: {e}")
            print(f"Standard Output: {e.output}")
            print(f"Standard Error: {e.stderr}")
        ######################################################################################

        ### READ IN COMPARISON RESULTS ###
        mtCompare = pd.read_csv(outPath+'/compare_'+method+'/compare_ht_mt.txt', sep='\t')
        rtCompare = pd.read_csv(outPath+'/compare_'+method+'/compare_ht_random.txt', sep='\t')

        ### FORMAT RESULTS ###
        blockHeader = ' --- METHOD: '+methods[method]+' --- '
        hmScore = "Host-Microbe Score:   " + str(mtCompare.iloc[0,1])
        maxMetric = "Max Stochastic Metric:  " + str(max(rtCompare.iloc[:,1]))
        normScore = 'Normalized Score: '+str(mtCompare.iloc[0,1]/max(rtCompare.iloc[:,1]))
        rtScore = 'Random Trees with Equivalent or More Congruent Score: '+str(len(rtCompare[rtCompare.iloc[:,1] <= mtCompare.iloc[0,1]]))
        totalTrees = 'Total Trees: '+ str(len(rtCompare))
        pval = 'P-Value: '+str(len(rtCompare[rtCompare.iloc[:,1] <= mtCompare.iloc[0,1]]) / len(rtCompare))+'\n'


        ### PRINT RESULTS ###
        print(blockHeader)
        print(hmScore)
        print(maxMetric)
        print(normScore)
        print(rtScore)
        print(totalTrees)
        print(pval)


        ### WRITE RESULTS TO FILE ###
        with open(outPath+'/compare_'+method+'/results_'+method+'.txt', 'w') as newfile:
            newfile.write(blockHeader+'\n'+hmScore+'\n'+maxMetric+'\n'+normScore+'\n'+rtScore+'\n'+totalTrees+'\n'+pval)
            newfile.close()


    ### REMOVE TEMPORARY FILES ###    
    os.remove(mtPathTmp)
