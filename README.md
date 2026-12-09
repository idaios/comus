## COMUS v3 ##
## This is the experimental version of CoMuS


## LOG

## 8/2/2017
## Add option to
## -- track migration events and
## -- microsatelites / repeats evolution


########### COMPILE ########
##To compile comus you can type

make

## To compile CoMuStats (version 3.2):
## CoMuStats needs libsequence 1.8.x (NOT 1.9 or later). To install
## libsequence 1.8.9 in $HOME/local (or give another folder):
cd CoMuStats2
bash install_libsequence.sh
make                      # or: make LIBSEQ=/other/folder
## A static binary, to copy to other Linux machines:
make static

## Run ./CoMuStats without arguments for the options. Examples:
./CoMuStats -input data.fa -outgroup last -npop 2 10 10 -sepPops -sfs
ms 20 1000 -t 5 > out.ms; ./CoMuStats -input out.ms -ms -npop 2 10 10 -pairwiseFst

