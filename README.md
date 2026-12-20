## CircDiscoverer
CircDiscoverer is a Comprehensive Resource for exploring circRNA-Protein interactions.

## Required Softwares and tools
- sra-toolkit (https://github.com/ncbi/sra-tools)  
- bedtools (v2.26.0)  
- CIRI2 (https://ciri-cookbook.readthedocs.io/en/latest/index.html)  
- seqkit (v0.15.0)
- CIRCexplorer2 and its requirements (https://circexplorer2.readthedocs.io/en/latest/tutorial/setup/)
- STAR (2.7.11a)


## Downloading Accession from NCBI-SRA (SRA.sh)
The script used for downloading the accession of any sequencing runs from the NCBI-SRA using the sra-toolkit is SRA.sh.
Briefly, to download the accessions using this script, users need to make a tab-separated text file called sra.text. E.g. if we want to download the run accessions of the CLIP data of a protein called FUS, the sra.text will contain as follows:

SRR11539497     FUS

More importantly, the sra-toolkit will automatically download the cleaned paired or single-ended fastq file with low-quality reads and adaptors trimmed using fastp. Lets say if SRR11539497 is a single-ended read, the output file will be FUS_cleaned.fastq and if its a paired-ended read, the output file will be FUS_1_cleaned.fastq and FUS_2_cleaned.fastq.

Additionally, lets say we want to download the SRA accessions of a protein, say FUS, containing three biological replicates, e.g. SRR11539497, SRR11539498, SRR11539499, in this case of multiple replicates, prepare the sra.text as given in the main repository. Additionally, when you have more such proteins with single or multiple replicates, follow the same strategy as sra.text given in the repository.

After executing the SRA.sh script on the sra.text, clean, adaptor and low quality reads trimmed files will be obtained automatically based on wether the read is single or paired ended as discussed above



## Running CIRI2 on the fastq file obtained (BWA.sh)

After the fastq files are obtained, they can be subjected to running CIRI2 to determine the circRNA using the script called BWA2.sh. Briefly, this script automatically analyzes the obtained single and paired-end reads to determine the length range within them. If the minimum length range of the reads in the files is less than 50nt, then this script can't run CIRI2 on it, if the length of reads is more than 50, then CIRI2 is executed on it, giving the respective output.

## Script to obtain shortened backsplice junction (backsplice.sh)

The script, i.e., backsplice.sh, is used to obtain shortened backsplice junction. Briefly, any circRNA of any length, eg, 1000, 2000 or 10,000nt length range, when passed into the backsplice.sh script in the final produces a uniform shortened equal length of the circRNA, in which the middle or half of the shortened length contains the backsplice junction.

The part in the script, i.e., "(seq,length(seq)/2-25,50)}" can be varied according to the users. In this e.g., if we pass any length of circRNA in this script, in final, we will get 50 nt length of all the circRNAs with the middle portion, i.e., 25th position containing the backsplice junction.


## Script to design guide RNAs (gRNA.sh)

Once the shortened backsplice junction of all the circRNAs is obtained, with the users knowing where the backsplice junction is present, then the users can design guide RNAs of various lengths covering the backsplice junction.

E.g., in the code in the script, i.e., awk '/^>/ {print; next} {print substr($0, 30, 23)}' "$files" > "${gene}_1.sgrna.fa", it means starting from 30th position in the shortened backsplice junction read, we need 23nt guide RNA. Likewise, the script can be adjusted according to the users.

## Script to design qRT-PCR primers (Design_primers.py)

To design qRT-PCR primers for producing amplicons in the range of 120-200bp using primer3, we have presented a script called Design_primers.py. The input to this script are 
a) sree.fa: This file contains shortened 200nt circRNA sequences, where the backsplice junction of these shortened circRNA sequences lie in the 100th position. This sree.fa can also be renamed to any file name based on the user's requirement, and this file can be obtained from the script called backsplice.sh, where the parameter i.e. "(seq,length(seq)/2-25,50)}" should be made to "(seq,length(seq)/2-100,200)}". 

The output produced on executing Design_primers.py is a main file named output.txt (details given in the GitHub). The other files include :

- less.fa: This file contains sequences less than 120 nt
- failed.fa: This file contains all those sequences with a length of at least 120 nt for which primer3 couldn't design primer pairs, this file can be used to design primers following non-standard rules without primer3.

## Script to design qRT-PCR primers without primer3 using non-standard rules (non_std.py)
The main input for this script is a file named failed.fa, which contains sequences for which primer3 couldn't design primers. Executing this script generates a file named primers.tsv as shown in the Github.

## Script to scan RNA motifs of proteins in the circRNA (find.py)

To scan the RNA motifs in the circRNA sequences, the script is find.py. Briefly, users first need to make a tab-separated file called motif.text. The column 1 of the file will be Motif, where we take the repective motif sequences and column 2 will be hgnc_symbol, where ahead of the motif sequences will be the name of the proteins corresponding to the motifs


Here, the Motif column represents the RNA motifs, and the hgnc_symbol represents the name of the Protein.

## ## Script to run STAR on the fastq files (MAP.sh)

The script MAP.sh will automatically run the STAR on the Single and the paired-end files, and produce the Chimeric junction file for each of the fastq file, and the chimeric junction file should be immediately renamed to Chimeric.out.junction, that is then proceeded for finding circRNAs by CIRCexplorer2 using the script called circexplorer.sh

## Script to find circRNAs using circExplorer2 after running the STAR through MAP.sh
After running the script MAP.sh, whatever chimeric junction file we will obtain, just rename each of the chimeric junction file to Chimeric.out.junction and run the circexplorer.sh, which will list all the circRNAs detected by circExplorer2




