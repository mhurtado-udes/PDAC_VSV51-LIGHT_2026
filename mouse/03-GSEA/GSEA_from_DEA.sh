#!/bin/bash

#VARIABLES DEFINITION
WD="[WORKING DIRECTORY]"

GSEA_DIR="[GSEA SOFTWARE DIRECTORY]"

GMX_FILE="ftp.broadinstitute.org://pub/gsea/msigdb/mouse/gene_sets/mh.all.v2026.1.Mm.symbols.gmt"
CHIP="ftp.broadinstitute.org://pub/gsea/msigdb/mouse/annotations/Mouse_Ensembl_Gene_ID_MSigDB.v2026.1.Mm.chip"
RNK_DIR="[PATH TO .RNK FILES FILES WITH LFC VALUES"

#CHANGE INTO WD AND LOG GENERATION
cd "$WD"
if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

touch file.log
if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

exec 1> >(tee -a file.log) 2>&1
if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

#PROCESS START
echo '**************************************************'
echo 'STARTING PROCESS ...'

date -R
if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

echo $BASH_VERSION
if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

#1-SCRIPT BODY
echo '**************************************************'
echo 'EXECUTING SCRIPT BODY ...'

mkdir "$WD"/output
if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

mkdir "$WD"/output/temp
if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

ls "$RNK_DIR"/*.rnk > "$WD"/output/temp/rnk_files.txt
if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

while read RNK_FILE; do

  OUTPUT_DIR=`echo $RNK_FILE | sed "s,$RNK_DIR,$WD/output,g" | sed 's/.rnk//g'`

  "$GSEA_DIR"/gsea-cli.sh GSEAPreranked -gmx "$GMX_FILE" -collapse Collapse -mode Abs_max_of_probes -norm meandiv -nperm 1000 -rnd_seed timestamp -rnk "$RNK_FILE" -scoring_scheme weighted -rpt_label my_analysis -chip "$CHIP" -create_svgs false -include_only_symbols true -make_sets true -plot_top_x 20 -set_max 500 -set_min 15 -zip_report false -out "$OUTPUT_DIR"
  if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi
  
done < "$WD"/output/temp/rnk_files.txt

if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

# rm -r "$WD"/output/temp
# if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

#PROCESS END
echo '**************************************************'
echo 'ENDING PROCESS ...'

date -R
if [ $? -ne 0 ]; then echo 'Script ended with errors.'; exit 1; fi

#END
echo '**************************************************'
