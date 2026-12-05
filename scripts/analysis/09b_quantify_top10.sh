#!/bin/bash
#$ -r n
#$ -N RNA_quantify_d_jobOutput
#$ -q largemem

# created by: Elizabeth Brooks

# script to count the number of sequences shared across the top 10 sequences for the runs
# usage: qsub 09b_quantify_top10.sh inputRun
# usage ex: bash 09b_quantify_top10.sh r8_S8_L001

# retrieve input run name
inputRun=$1

# retrieve the analysis type
analysisTag=$(grep "analysis:" ../../"inputs/inputPaths_HPC.txt" | tr -d " " | sed "s/analysis://g")

# retrieve analysis outputs absolute path
outputsPath=$(grep "outputs:" ../../"inputs/inputPaths_HPC.txt" | tr -d " " | sed "s/outputs://g")

# retrieve the inputs path
inputsPath=$outputsPath"/06_formatted"

# retrieve input sequences
inputSeqs=$inputsPath"/"$inputRun"_formatted_above2.fa"

# process just the top 10 most abundant sequences
tablesOut=$outputsPath"/09d_quantified_top10_above2"

# make a new directory for analysis
mkdir $tablesOut

# move to outputs directory
cd $tablesOut

# name formatted sequences file
fmtSeqs=$tablesOut"/"$inputRun"_formatted.tmp.fa"

# re-format input sequences for processing
# process just the top 10 most abundant sequences
cat $inputSeqs | tr "\n" "," | sed "s/>/\n>/g" | sed "s/,$//g" | sed '/^[[:space:]]*$/d' | head -10 > $fmtSeqs

# name output file
countsPlotOut=$tablesOut"/"$inputRun"_counts_plot_table.csv"

# retrieve header
inputHeader="run_name,sequence_ID,read_counts,sequence"

# add the run names to the header 
headerPlot=$(echo $inputHeader",counts,counts_run_name")

# add a header to the counts data outputs files
echo $headerPlot > $countsPlotOut

# status message
echo "Beginning analysis of $inputRun ..."

# loop over round sequences
while read data; do
	# clean up the run name
	seqData=$(echo $data | sed "s/>r//g")
	# remove the sequence
	dataNoSeq=$(echo $seqData | cut -d"," -f1-3)
	# retrieve the seq
	seq=$(echo $seqData | cut -d"," -f4)
	# update the count data
	countData=$dataNoSeq","$seq
	countDataOut=$countData
	# status message
	echo "Processing $seq ..."
	# loop over each round sequences file
	for f2 in $outputsPath"/05_combined/"*_combined\.RC\.fa; do
		# retrieve run name
		runName=$(basename $f2 | sed "s/_S.*_L001_combined\.RC\.fa//g" | sed "s/r//g" | sed "s/21-/_/g")
		# count the number of seq occurances in each round
		numReads=$(cat $f2 | grep -wc $seq)
		# add the number of seqs for the round
		countDataOut=$(echo $countDataOut","$numReads)
		# add the counts data to the outputs file
		echo $countData","$numReads","$runName >> $countsPlotOut
	done
done < $fmtSeqs

# clean up
rm $fmtSeqs

# status message
echo "Analysis complete!"
