#!/bin/bash

# created by: Elizabeth Brooks

# script to run job scripts that count the number of sequences shared across runs
# usage: bash 09_quantification.sh
## quantification of sequences with at least 3 reads

# loop over each input run num
for runNum in {1..8}; do 
	# loop over each run data num
	for dataNum in {1..8}; do 
		# setup run name tags
		runInput="r"$runNum"_S"$runNum"_L001"
		runData="r"$dataNum"_S"$dataNum"_L001"
		# status message
		echo "Beginning analysis of $runInput over $runData ..."
		# submit job script
		qsub 09a_quantify.sh $runInput $runData
	done
	# status message
	echo "Beginning analysis of $runInput top 10 sequences..."
	# submit job scripts for the top 10 sequences per round
	qsub 09b_quantify.sh $runInput
done

# status message
echo "Analysis complete!"
