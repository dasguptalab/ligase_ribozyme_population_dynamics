#!/usr/bin/env Rscript

# R script to create overhang conservation plots
# usage: 07_overhang_number_regions.R

# turn of scientific notation
options(scipen=10000)

# import libraries
library(ggplot2)
library(rcartocolor)
library(stringr)
library(dplyr)

# color blind safe plotting palette
safe_colors <- c(carto_pal(name="Safe"), palette.colors(palette = "Okabe-Ito"))

# set the number of rounds
num_rounds <- 8

# numbers of high quality reads
quality <- c(1039660, 1067585, 1033048, 866423, 981844, 916485, 582260, 889374)
#unique_reads <- c(1036229, 1063996, 1029483, 863123, 966495, 500507, 92366, 108529)
#above_two_reads <- c(18, 19, 26, 27, 1585, 10626, 7230, 6315)

# set outputs directory
out_dir <- "/Users/bamflappy/PfrenderLab/RNA_evolution/outputs/tables_and_figures/overhang_number_regions_above2"
#out_dir <- args[2]
dir.create(out_dir, showWarnings = FALSE)

# read in identity data
identityFile <- "/Users/bamflappy/PfrenderLab/RNA_evolution/outputs/13b_overhang_conservation_above2/overhang_data_wobble.csv"
#seqsFile <- args[3]
complement_data_rounds <- read.csv(identityFile)

# replace NAs with zeros
complement_data_rounds[is.na(complement_data_rounds)] <- 0

# copy data frame for later plotting
complement_data <- complement_data_rounds

#keep sequences with at least a 4bp consecutive match (100*4/8 = 50)
#complement_data_similar <- complement_data[complement_data$identity >= 50, c("sequence", "counts", "counts_run_name")]
complement_data_dissimilar <- complement_data[complement_data$identity < 50, c("run_name", "sequence_ID", "sequence", "counts", "counts_run_name", "complement", "identity")]
complement_data_dissimilar_round8 <- complement_data_dissimilar[complement_data_dissimilar$counts_run_name == "r8_S8_L001", c("run_name", "sequence_ID", "sequence", "counts", "complement", "identity")]

# read in sequences that have at least 90% identity to any peak
#seqs_identities <- read.csv("/Users/bamflappy/PfrenderLab/RNA_evolution/outputs/11b_family_identification_above2/family_identities_max_atLeast90.csv")
seqs_identities <- read.csv("/Users/bamflappy/PfrenderLab/RNA_evolution/outputs/11b_family_identification_above2/family_identities_max.csv")
seqs_identities <- seqs_identities[c("run_name", "sequence_ID", "sequence", "peak_cluster_ID", "peak_identity")]

# read in family data
fam_data <- read.csv("/Users/bamflappy/PfrenderLab/RNA_evolution/outputs/tables_and_figures/ST2_family_table/r8_family_count_data.csv")

# setup cluster list
cluster_list <- fam_data$cluster_ID

# loop over each cluster
seqs_identities$family_ID <- NA
for (cluster_num in min(cluster_list):max(cluster_list)) {
  # add family IDs
  seqs_identities[seqs_identities$peak_cluster_ID == cluster_num, "family_ID"] <- fam_data[fam_data$cluster_ID == cluster_num, "family_ID"]
}

# add families
complement_data_dissimilar_round8_identities <- right_join(seqs_identities, complement_data_dissimilar_round8, by=c("run_name", "sequence_ID"), keep = FALSE)

# clean up data
#complement_data_dissimilar_round8_out <- complement_data_dissimilar_round8_identities[c("counts", "sequence.y", "family_ID", "peak_identity", "complement", "identity")]
#colnames(complement_data_dissimilar_round8_out) <- c("counts", "sequence", "family_ID", "peak_identity", "complement", "identity")
complement_data_dissimilar_round8_out <- complement_data_dissimilar_round8_identities[c("counts", "sequence.y", "family_ID", "peak_identity")]
colnames(complement_data_dissimilar_round8_out) <- c("counts", "sequence", "family_ID", "peak_identity")

# output dissimilar sequence data
write.csv(complement_data_dissimilar_round8_identities, file = paste(out_dir, "/overhang_conservation_wobble_dissimilar_round8_identities.csv", sep = ""), row.names = FALSE, quote = FALSE)
write.csv(complement_data_dissimilar_round8_out, file = paste(out_dir, "/overhang_conservation_wobble_dissimilar_round8.csv", sep = ""), row.names = FALSE, quote = FALSE)

# replace 0's and 3's with <4
complement_data[complement_data$tag == 0, "tag"] <- "<4"
complement_data[complement_data$tag == 3, "tag"] <- "<4"

# vectors of bins (total, consecutive, gaped)
#tag_bins <- unique(complement_data$tag)
tag_bins <- c("<4", "4", "5", "3_3", "6", "4_3", "3_4", "7", "8")

# set data lengths
data_length <- length(tag_bins)

# list of round IDs
round_list <- unique(complement_data$run_name)

# initialize data frame for identity bin counts
complement_counts_sorted <- data.frame(
  run_name = rep(NA, data_length),
  tag = rep(NA, data_length),
  counts = rep(NA, data_length),
  counts_unique = rep(NA, data_length),
  frac_abundance = rep(NA, data_length),
  frac_abundance_unique = rep(NA, data_length)
)
complement_counts_out <- data.frame()

# loop over each run
for (run_num in min(round_list):max(round_list)) {
  # loop over tag bins
  for (bin_index in 1:data_length) {
    # retrieve current tag
    cur_tag <- tag_bins[bin_index]
    # add run ID
    complement_counts_sorted$run_name[bin_index] <- run_num
    # add tag
    complement_counts_sorted$tag[bin_index] <- cur_tag
    # set the counts run name
    counts_run_num <- paste("r", run_num, "_S", run_num, "_L001", sep = "")
    # set the number of unique sequences
    seq_data_length <- nrow(complement_data[complement_data$run_name == run_num,])
    # add overhang complement counts
    complement_counts_sorted$counts[bin_index] <- sum(complement_data[complement_data$tag == cur_tag & complement_data$run_name == run_num & complement_data$counts_run_name == counts_run_num, "counts"])
    # add overhang complement unique counts
    complement_counts_sorted$counts_unique[bin_index] <- nrow(complement_data[complement_data$tag == cur_tag & complement_data$run_name == run_num & complement_data$counts_run_name == counts_run_num,])
    # add fraction abundance
    complement_counts_sorted$frac_abundance_unique[bin_index] <- complement_counts_sorted$counts_unique[bin_index]/seq_data_length
    complement_counts_sorted$frac_abundance[bin_index] <- complement_counts_sorted$counts[bin_index]/quality[run_num]
    #complement_counts_sorted$frac_abundance[bin_index] <- complement_counts_sorted$counts[bin_index]/above_two_reads[run_num]
  }
  # add current run data
  complement_counts_out <- rbind(complement_counts_out, complement_counts_sorted)
}

# add percent counts
complement_counts_out$perc_abundance_unique <- 100*complement_counts_out$frac_abundance_unique
complement_counts_out$perc_abundance <- 100*complement_counts_out$frac_abundance

# export data
write.csv(complement_counts_out, file = paste(out_dir, "/", counts_run_num, "_overhang_conservation_wobble.csv", sep = ""), row.names = FALSE, quote = FALSE)

# loop over each run
#for (run_num in 1:8) {
# calculate fraction abundance
#  complement_counts_sorted[complement_counts_sorted$run_name == run_num, "frac_abundance_unique"] <- complement_counts_sorted[complement_counts_sorted$run_name == run_num, "counts_unique"]/unique_reads[run_num]
#}
# calculate percent abundance
#complement_counts_sorted$perc_abundance_unique <- complement_counts_sorted$frac_abundance_unique*100

# get lists of tags
#tag_list <- unique(complement_counts_out$tag)
tag_list <- c("8", "7", "4_3", "3_4", "6", "3_3", "5", "4", "<4")

# add mapping table
identity_mappings <- data.frame(
  tag = tag_list,
  colors = safe_colors[1:9]
)

# add placeholder columns
complement_counts_out$colors <- NA

# loop over each possible tag label
for (label_num in 1:nrow(identity_mappings)) {
  # set tag colors for plotting
  ifelse(
    complement_counts_out$tag == identity_mappings$tag[label_num], 
    complement_counts_out[complement_counts_out$tag == identity_mappings$tag[label_num], "colors"] <- identity_mappings$colors[label_num], 
    NA
  )
}

# setup data for plotting
complement_counts_out$tag <- as.factor(complement_counts_out$tag)
#complement_counts_out <- complement_counts_out[complement_counts_out$tag != 3,]
#complement_counts_out <- complement_counts_out[complement_counts_out$tag != 4,]

# sort the data for plotting
complement_counts_total <-  complement_counts_out %>% arrange(factor(tag, levels = tag_list))
complement_counts_total$tag <- factor(complement_counts_total$tag, levels = c("8", "7", "4_3", "3_4", "6", "3_3", "5", "4", "<4"))

# export data
write.csv(complement_counts_sorted, file = paste(out_dir, "/overhang_conservation_wobble.csv", sep = ""), row.names = FALSE, quote = FALSE)
write.csv(complement_counts_total, file = paste(out_dir, "/overhang_conservation_wobble_total.csv", sep = ""), row.names = FALSE, quote = FALSE)

# remove overhang matches of 2
complement_data$all_identities_3plus <- str_remove_all(complement_data$all_identities, "25")
complement_data$all_tags_3plus <- str_remove_all(complement_data$all_tags, "2")
complement_data$all_identities_3plus <- gsub("(.)\\1+", "\\1", complement_data$all_identities_3plus)
complement_data$all_tags_3plus <- gsub("(.)\\1+", "\\1", complement_data$all_tags_3plus)
complement_data$all_identities_3plus <- sub("^;", "", complement_data$all_identities_3plus)
complement_data$all_tags_3plus <- sub("^;", "", complement_data$all_tags_3plus)

# initialize data column
complement_data$num_regions <- NA
complement_data$num_regions_gapped <- NA
complement_data$num_regions_not_gapped <- NA
complement_data$num_regions_3 <- NA
complement_data$num_regions_4 <- NA
complement_data$num_regions_under5 <- NA
complement_data$num_regions_5 <- NA
complement_data$num_regions_6 <- NA
complement_data$num_regions_7 <- NA
complement_data$num_regions_8 <- NA
complement_data$num_regions_4plus <- NA
complement_data$num_regions_5plus <- NA

# count number of complementary regions
complement_data$num_regions_3 <- str_count(complement_data$all_identities_3plus,"37.5")
complement_data$num_regions_4 <- str_count(complement_data$all_identities_3plus,"50")
complement_data$num_regions_under5 <- str_count(complement_data$all_identities_3plus,"37.5") + str_count(complement_data$all_tags_3plus,"50")
complement_data$num_regions_5 <- str_count(complement_data$all_identities_3plus,"62.5")
complement_data$num_regions_6 <- str_count(complement_data$all_identities_3plus,"75")
complement_data$num_regions_7 <- str_count(complement_data$all_identities_3plus,"87.5")
#complement_data$num_regions_8 <- str_count(complement_data$all_identities_3plus,"100")
complement_data$num_regions_8 <- str_count(complement_data$all_identities_3plus,"10")
#complement_data$num_regions_4plus <- complement_data$num_regions_4 + complement_data$num_regions_5 + complement_data$num_regions_6 + complement_data$num_regions_7 + complement_data$num_regions_8
complement_data$num_regions_4plus <- str_count(complement_data$all_identities_3plus,"50") + str_count(complement_data$all_identities_3plus,"62.5") + str_count(complement_data$all_identities_3plus,"75") + str_count(complement_data$all_identities_3plus,"87.5") + str_count(complement_data$all_identities_3plus,"10")
#complement_data$num_regions_5plus <- complement_data$num_regions_5 + complement_data$num_regions_6 + complement_data$num_regions_7 + complement_data$num_regions_8
complement_data$num_regions_5plus <- str_count(complement_data$all_identities_3plus,"62.5") + str_count(complement_data$all_identities_3plus,"75") + str_count(complement_data$all_identities_3plus,"87.5") + str_count(complement_data$all_identities_3plus,"10")
#complement_data$num_regions <- complement_data$num_regions_3 + complement_data$num_regions_4plus
complement_data$num_regions <- str_count(complement_data$all_identities_3plus,";")+1
complement_data$num_regions_gapped <- str_count(complement_data$all_tags_3plus,"_")
#complement_data$num_regions_not_gapped <- complement_data$num_regions - complement_data$num_regions_gapped
complement_data$num_regions_not_gapped <- (str_count(complement_data$all_identities_3plus,";")+1) - str_count(complement_data$all_tags_3plus,"_")

# update for no matches
complement_data[complement_data$all_identities_3plus == 0, "num_regions"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_gapped"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_not_gapped"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_3"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_4"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_under5"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_5"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_6"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_7"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_8"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_4plus"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_5plus"] <- 0

# get min number of regions 
min_regions <- min(complement_data$num_regions, na.rm = TRUE)
min_regions_gapped <- min(complement_data$num_regions_gapped, na.rm = TRUE)
min_regions_not_gapped <- min(complement_data$num_regions_not_gapped, na.rm = TRUE)
min_regions_3 <- min(complement_data$num_regions_3, na.rm = TRUE)
min_regions_4 <- min(complement_data$num_regions_4, na.rm = TRUE)
min_regions_under5 <- min(complement_data$num_regions_under5, na.rm = TRUE)
min_regions_5 <- min(complement_data$num_regions_5, na.rm = TRUE)
min_regions_6 <- min(complement_data$num_regions_6, na.rm = TRUE)
min_regions_7 <- min(complement_data$num_regions_7, na.rm = TRUE)
min_regions_8 <- min(complement_data$num_regions_8, na.rm = TRUE)
min_regions_4plus <- min(complement_data$num_regions_4plus, na.rm = TRUE)
min_regions_5plus <- min(complement_data$num_regions_5plus, na.rm = TRUE)

# get max number of regions 
max_regions <- max(complement_data$num_regions, na.rm = TRUE)
max_regions_gapped <- max(complement_data$num_regions_gapped, na.rm = TRUE)
max_regions_not_gapped <- max(complement_data$num_regions_not_gapped, na.rm = TRUE)
max_regions_3 <- max(complement_data$num_regions_3, na.rm = TRUE)
max_regions_4 <- max(complement_data$num_regions_4, na.rm = TRUE)
max_regions_under5 <- max(complement_data$num_regions_under5, na.rm = TRUE)
max_regions_5 <- max(complement_data$num_regions_5, na.rm = TRUE)
max_regions_6 <- max(complement_data$num_regions_6, na.rm = TRUE)
max_regions_7 <- max(complement_data$num_regions_7, na.rm = TRUE)
max_regions_8 <- max(complement_data$num_regions_8, na.rm = TRUE)
max_regions_4plus <- max(complement_data$num_regions_4plus, na.rm = TRUE)
max_regions_5plus <- max(complement_data$num_regions_5plus, na.rm = TRUE)

# setup data lengths
min_rounds <- 1
data_length <- (max_regions)*num_rounds
data_length_gapped <- (max_regions_gapped+1)*num_rounds
data_length_not_gapped <- (max_regions_not_gapped+1)*num_rounds
data_length_3 <- (max_regions_3+1)*num_rounds
data_length_4 <- (max_regions_4+1)*num_rounds
data_length_under5 <- (max_regions_under5+1)*num_rounds
data_length_5 <- (max_regions_5+1)*num_rounds
data_length_6 <- (max_regions_6+1)*num_rounds
data_length_7 <- (max_regions_7+1)*num_rounds
data_length_8 <- (max_regions_8+1)*num_rounds
data_length_4plus <- (max_regions_4plus+1)*num_rounds
data_length_5plus <- (max_regions_5plus+1)*num_rounds

# determine the frequency of the numbers of regions
region_data <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions)),
  num_regions = c(rep(seq(min_regions, max_regions), each = num_rounds)),
  freq_regions = rep(NA, data_length),
  prop_regions = rep(NA, data_length),
  region_color = rep(NA, data_length) 
)
region_data_gapped <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_gapped+1)),
  num_regions = c(rep(seq(min_regions_gapped, max_regions_gapped), each = num_rounds)),
  freq_regions = rep(NA, data_length_gapped),
  prop_regions = rep(NA, data_length_gapped),
  region_color = rep(NA, data_length_gapped) 
)
region_data_not_gapped <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_not_gapped+1)),
  num_regions = c(rep(seq(min_regions_not_gapped, max_regions_not_gapped), each = num_rounds)),
  freq_regions = rep(NA, data_length_not_gapped),
  prop_regions = rep(NA, data_length_not_gapped),
  region_color = rep(NA, data_length_not_gapped) 
)
region_data_3 <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_3+1)),
  num_regions = c(rep(seq(min_regions_3, max_regions_3), each = num_rounds)),
  freq_regions = rep(NA, data_length_3),
  prop_regions = rep(NA, data_length_3),
  region_color = rep(NA, data_length_3) 
)
region_data_4 <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_4)+1),
  num_regions = c(rep(seq(min_regions_4, max_regions_4), each = num_rounds)),
  freq_regions = rep(NA, data_length_4),
  prop_regions = rep(NA, data_length_4),
  region_color = rep(NA, data_length_4) 
)
region_data_under5 <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_under5+1)),
  num_regions = c(rep(seq(min_regions_under5, max_regions_under5), each = num_rounds)),
  freq_regions = rep(NA, data_length_under5),
  prop_regions = rep(NA, data_length_under5),
  region_color = rep(NA, data_length_under5) 
)
region_data_5 <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_5+1)),
  num_regions = c(rep(seq(min_regions_5, max_regions_5), each = num_rounds)),
  freq_regions = rep(NA, data_length_5),
  prop_regions = rep(NA, data_length_5),
  region_color = rep(NA, data_length_5) 
)
region_data_6 <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_6+1)),
  num_regions = c(rep(seq(min_regions_6, max_regions_6), each = num_rounds)),
  freq_regions = rep(NA, data_length_6),
  prop_regions = rep(NA, data_length_6),
  region_color = rep(NA, data_length_6) 
)
region_data_7 <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_7+1)),
  num_regions = c(rep(seq(min_regions_7, max_regions_7), each = num_rounds)),
  freq_regions = rep(NA, data_length_7),
  prop_regions = rep(NA, data_length_7),
  region_color = rep(NA, data_length_7) 
)
region_data_8 <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_8+1)),
  num_regions = c(rep(seq(min_regions_8, max_regions_8), each = num_rounds)),
  freq_regions = rep(NA, data_length_8),
  prop_regions = rep(NA, data_length_8),
  region_color = rep(NA, data_length_8) 
)
region_data_4plus <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_4plus+1)),
  num_regions = c(rep(seq(min_regions_4plus, max_regions_4plus), each = num_rounds)),
  freq_regions = rep(NA, data_length_4plus),
  prop_regions = rep(NA, data_length_4plus),
  region_color = rep(NA, data_length_4plus) 
)
region_data_5plus <- data.frame(
  run_name = rep(seq(min_rounds, num_rounds), (max_regions_5plus+1)),
  num_regions = c(rep(seq(min_regions_5plus, max_regions_5plus), each = num_rounds)),
  freq_regions = rep(NA, data_length_5plus),
  prop_regions = rep(NA, data_length_5plus),
  region_color = rep(NA, data_length_5plus) 
)

# loop over each round
for (round_num in min_rounds:num_rounds) {
  # loop over each number of regions
  for (region_num in min_regions:max_regions) {
    region_data[region_data$run_name == round_num & region_data$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions"])[as.character(region_num)])
    if (round_num == 0) {
      region_data[region_data$run_name == round_num & region_data$num_regions == region_num, "prop_regions"] <- region_data[region_data$run_name == round_num & region_data$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data[region_data$run_name == round_num & region_data$num_regions == region_num, "prop_regions"] <- region_data[region_data$run_name == round_num & region_data$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data[region_data$run_name == round_num & region_data$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num]
  }
  # loop over each number of gapped regions
  for (region_num in min_regions_gapped:max_regions_gapped) {
    region_data_gapped[region_data_gapped$run_name == round_num & region_data_gapped$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_gapped"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_gapped[region_data_gapped$run_name == round_num & region_data_gapped$num_regions == region_num, "prop_regions"] <- region_data_gapped[region_data_gapped$run_name == round_num & region_data_gapped$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_gapped[region_data_gapped$run_name == round_num & region_data_gapped$num_regions == region_num, "prop_regions"] <- region_data_gapped[region_data_gapped$run_name == round_num & region_data_gapped$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_gapped[region_data_gapped$run_name == round_num & region_data_gapped$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
  # loop over each number of not gapped regions
  for (region_num in min_regions_not_gapped:max_regions_not_gapped) {
    region_data_not_gapped[region_data_not_gapped$run_name == round_num & region_data_not_gapped$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_not_gapped"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_not_gapped[region_data_not_gapped$run_name == round_num & region_data_not_gapped$num_regions == region_num, "prop_regions"] <- region_data_not_gapped[region_data_not_gapped$run_name == round_num & region_data_not_gapped$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_not_gapped[region_data_not_gapped$run_name == round_num & region_data_not_gapped$num_regions == region_num, "prop_regions"] <- region_data_not_gapped[region_data_not_gapped$run_name == round_num & region_data_not_gapped$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_not_gapped[region_data_not_gapped$run_name == round_num & region_data_not_gapped$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
  # loop over each number of regions with 3 base complementarity
  for (region_num in min_regions_3:max_regions_3) {
    region_data_3[region_data_3$run_name == round_num & region_data_3$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_3"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_3[region_data_3$run_name == round_num & region_data_3$num_regions == region_num, "prop_regions"] <- region_data_3[region_data_3$run_name == round_num & region_data_3$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_3[region_data_3$run_name == round_num & region_data_3$num_regions == region_num, "prop_regions"] <- region_data_3[region_data_3$run_name == round_num & region_data_3$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_3[region_data_3$run_name == round_num & region_data_3$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
  # loop over each number of regions with 4 base complementarity
  for (region_num in min_regions_4:max_regions_4) {
    region_data_4[region_data_4$run_name == round_num & region_data_4$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_4"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_4[region_data_4$run_name == round_num & region_data_4$num_regions == region_num, "prop_regions"] <- region_data_4[region_data_4$run_name == round_num & region_data_4$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_4[region_data_4$run_name == round_num & region_data_4$num_regions == region_num, "prop_regions"] <- region_data_4[region_data_4$run_name == round_num & region_data_4$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_4[region_data_4$run_name == round_num & region_data_4$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
  # loop over each number of regions with under 5 bases complementarity
  for (region_num in min_regions_under5:max_regions_under5) {
    region_data_under5[region_data_under5$run_name == round_num & region_data_under5$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_under5"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_under5[region_data_under5$run_name == round_num & region_data_under5$num_regions == region_num, "prop_regions"] <- region_data_under5[region_data_under5$run_name == round_num & region_data_under5$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_under5[region_data_under5$run_name == round_num & region_data_under5$num_regions == region_num, "prop_regions"] <- region_data_under5[region_data_under5$run_name == round_num & region_data_under5$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_under5[region_data_under5$run_name == round_num & region_data_under5$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
  # loop over each number of regions with 5 base complementarity
  for (region_num in min_regions_5:max_regions_5) {
    region_data_5[region_data_5$run_name == round_num & region_data_5$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_5"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_5[region_data_5$run_name == round_num & region_data_5$num_regions == region_num, "prop_regions"] <- region_data_5[region_data_5$run_name == round_num & region_data_5$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_5[region_data_5$run_name == round_num & region_data_5$num_regions == region_num, "prop_regions"] <- region_data_5[region_data_5$run_name == round_num & region_data_5$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_5[region_data_5$run_name == round_num & region_data_5$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
  # loop over each number of regions with 6 base complementarity
  for (region_num in min_regions_6:max_regions_6) {
    region_data_6[region_data_6$run_name == round_num & region_data_6$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_6"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_6[region_data_6$run_name == round_num & region_data_6$num_regions == region_num, "prop_regions"] <- region_data_6[region_data_6$run_name == round_num & region_data_6$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_6[region_data_6$run_name == round_num & region_data_6$num_regions == region_num, "prop_regions"] <- region_data_6[region_data_6$run_name == round_num & region_data_6$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_6[region_data_6$run_name == round_num & region_data_6$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
  # loop over each number of regions with 7 base complementarity
  for (region_num in min_regions_7:max_regions_7) {
    region_data_7[region_data_7$run_name == round_num & region_data_7$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_7"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_7[region_data_7$run_name == round_num & region_data_7$num_regions == region_num, "prop_regions"] <- region_data_7[region_data_7$run_name == round_num & region_data_7$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_7[region_data_7$run_name == round_num & region_data_7$num_regions == region_num, "prop_regions"] <- region_data_7[region_data_7$run_name == round_num & region_data_7$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_7[region_data_7$run_name == round_num & region_data_7$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
  # loop over each number of regions with 8 base complementarity
  for (region_num in min_regions_8:max_regions_8) {
    region_data_8[region_data_8$run_name == round_num & region_data_8$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_8"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_8[region_data_8$run_name == round_num & region_data_8$num_regions == region_num, "prop_regions"] <- region_data_8[region_data_8$run_name == round_num & region_data_8$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_8[region_data_8$run_name == round_num & region_data_8$num_regions == region_num, "prop_regions"] <- region_data_8[region_data_8$run_name == round_num & region_data_8$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_8[region_data_8$run_name == round_num & region_data_8$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
  # loop over each number of regions with 4 plus bases complementarity
  for (region_num in min_regions_4plus:max_regions_4plus) {
    region_data_4plus[region_data_4plus$run_name == round_num & region_data_4plus$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_4plus"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_4plus[region_data_4plus$run_name == round_num & region_data_4plus$num_regions == region_num, "prop_regions"] <- region_data_4plus[region_data_4plus$run_name == round_num & region_data_4plus$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_4plus[region_data_4plus$run_name == round_num & region_data_4plus$num_regions == region_num, "prop_regions"] <- region_data_4plus[region_data_4plus$run_name == round_num & region_data_4plus$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_4plus[region_data_4plus$run_name == round_num & region_data_4plus$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
  # loop over each number of regions with 5 plus bases complementarity
  for (region_num in min_regions_5plus:max_regions_5plus) {
    region_data_5plus[region_data_5plus$run_name == round_num & region_data_5plus$num_regions == region_num, "freq_regions"] <- unname(table(complement_data[complement_data$run_name == round_num, "num_regions_5plus"])[as.character(region_num)])
    if (round_num == 0) {
      region_data_5plus[region_data_5plus$run_name == round_num & region_data_5plus$num_regions == region_num, "prop_regions"] <- region_data_5plus[region_data_5plus$run_name == round_num & region_data_5plus$num_regions == region_num, "freq_regions"]/num_t0
    }else{
      region_data_5plus[region_data_5plus$run_name == round_num & region_data_5plus$num_regions == region_num, "prop_regions"] <- region_data_5plus[region_data_5plus$run_name == round_num & region_data_5plus$num_regions == region_num, "freq_regions"]/nrow(complement_data[complement_data$run_name == round_num,])
    }
    region_data_5plus[region_data_5plus$run_name == round_num & region_data_5plus$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5])[region_num+1]
  }
}

# verify counts
#round_num <- 1
#region_num <- 1
#complement_data[complement_data$run_name == round_num, "num_regions"]
#complement_data[complement_data$run_name == round_num, "num_regions_3"]
#complement_data[complement_data$run_name == round_num, "num_regions_4plus"]
#unname(table(complement_data[complement_data$run_name == round_num, "num_regions"])[as.character(region_num)])
#unname(table(complement_data[complement_data$run_name == round_num, "num_regions_3"])[as.character(region_num)])
#unname(table(complement_data[complement_data$run_name == round_num, "num_regions_4plus"])[as.character(region_num)])
#region_data[region_data$num_regions == region_num & region_data$run_name == round_num, "freq_regions"]
#region_data_3[region_data_3$num_regions == region_num & region_data_3$run_name == round_num, "freq_regions"]
#region_data_4plus[region_data_4plus$num_regions == region_num & region_data_4plus$run_name == round_num, "freq_regions"]
#nrow(complement_data[complement_data$run_name == region_num,])
#region_data[region_data$run_name == round_num & region_data$num_regions == region_num, "prop_regions"]
#region_data_3[region_data_3$run_name == round_num & region_data_3$num_regions == region_num, "prop_regions"]
#region_data_4plus[region_data_4plus$run_name == round_num & region_data_4plus$num_regions == region_num, "prop_regions"]

# set NAs to 0
region_data[is.na(region_data)] <- 0
region_data_gapped[is.na(region_data_gapped)] <- 0
region_data_not_gapped[is.na(region_data_not_gapped)] <- 0
region_data_3[is.na(region_data_3)] <- 0
region_data_4[is.na(region_data_4)] <- 0
region_data_under5[is.na(region_data_under5)] <- 0
region_data_5[is.na(region_data_5)] <- 0
region_data_6[is.na(region_data_6)] <- 0
region_data_7[is.na(region_data_7)] <- 0
region_data_8[is.na(region_data_8)] <- 0
region_data_4plus[is.na(region_data_4plus)] <- 0
region_data_5plus[is.na(region_data_5plus)] <- 0

# calculate proportions
region_data$prop_regions <- region_data$prop_regions*100
region_data_gapped$prop_regions <- region_data_gapped$prop_regions*100
region_data_not_gapped$prop_regions <- region_data_not_gapped$prop_regions*100
region_data_3$prop_regions <- region_data_3$prop_regions*100
region_data_4$prop_regions <- region_data_4$prop_regions*100
region_data_under5$prop_regions <- region_data_under5$prop_regions*100
region_data_5$prop_regions <- region_data_5$prop_regions*100
region_data_6$prop_regions <- region_data_6$prop_regions*100
region_data_7$prop_regions <- region_data_7$prop_regions*100
region_data_8$prop_regions <- region_data_8$prop_regions*100
region_data_4plus$prop_regions <- region_data_4plus$prop_regions*100
region_data_5plus$prop_regions <- region_data_5plus$prop_regions*100

# loop over each round for max_regions, max_regions_not_gapped, max_regions_3, max_regions_under5
freq_regions_rounds <- rep(NA, num_rounds)
prop_regions_rounds <- rep(NA, num_rounds)
freq_regions_rounds_not_gapped <- rep(NA, num_rounds)
prop_regions_rounds_not_gapped <- rep(NA, num_rounds)
freq_regions_rounds_3 <- rep(NA, num_rounds)
prop_regions_rounds_3 <- rep(NA, num_rounds)
freq_regions_rounds_under5 <- rep(NA, num_rounds)
prop_regions_rounds_under5 <- rep(NA, num_rounds)
for (round_num in 0:num_rounds) {
  # combine rows for number of regions >6
  freq_regions_rounds[round_num] <- sum(region_data[region_data$run_name == round_num & region_data$num_regions > 6, "freq_regions"])
  prop_regions_rounds[round_num] <- sum(region_data[region_data$run_name == round_num & region_data$num_regions > 6, "prop_regions"])
  freq_regions_rounds_not_gapped[round_num] <- sum(region_data_not_gapped[region_data_not_gapped$run_name == round_num & region_data_not_gapped$num_regions > 6, "freq_regions"])
  prop_regions_rounds_not_gapped[round_num] <- sum(region_data_not_gapped[region_data_not_gapped$run_name == round_num & region_data_not_gapped$num_regions > 6, "prop_regions"])
  freq_regions_rounds_3[round_num] <- sum(region_data_3[region_data_3$run_name == round_num & region_data_3$num_regions > 6, "freq_regions"])
  prop_regions_rounds_3[round_num] <- sum(region_data_3[region_data_3$run_name == round_num & region_data_3$num_regions > 6, "prop_regions"])
  freq_regions_rounds_under5[round_num] <- sum(region_data_under5[region_data_under5$run_name == round_num & region_data_under5$num_regions > 6, "freq_regions"])
  prop_regions_rounds_under5[round_num] <- sum(region_data_under5[region_data_under5$run_name == round_num & region_data_under5$num_regions > 6, "prop_regions"])
}

# create updated data frame for plotting for max_regions, max_regions_not_gapped, max_regions_3, max_regions_under5
region_data_out <- region_data[region_data$num_regions <= 6,]
region_data_subset <- cbind(
  run_name = round_list,
  num_regions = rep(">6", num_rounds),
  freq_regions = freq_regions_rounds,
  prop_regions = prop_regions_rounds,
  region_color = rep(region_data[region_data$num_regions == 7, "region_color"][1], num_rounds)
)
region_data_out <- rbind(region_data_out, region_data_subset)
region_data_out_not_gapped <- region_data_not_gapped[region_data_not_gapped$num_regions <= 6,]
region_data_subset_not_gapped <- cbind(
  run_name = round_list,
  num_regions = rep(">6", num_rounds),
  freq_regions = freq_regions_rounds_not_gapped,
  prop_regions = prop_regions_rounds_not_gapped,
  region_color = rep(region_data_not_gapped[region_data_not_gapped$num_regions == 7, "region_color"][1], num_rounds)
)
region_data_out_not_gapped <- rbind(region_data_out_not_gapped, region_data_subset_not_gapped)
region_data_out_3 <- region_data_3[region_data_3$num_regions <= 6,]
region_data_subset_3 <- cbind(
  run_name = round_list,
  num_regions = rep(">6", num_rounds),
  freq_regions = freq_regions_rounds_3,
  prop_regions = prop_regions_rounds_3,
  region_color = rep(region_data_3[region_data_3$num_regions == 7, "region_color"][1], num_rounds)
)
region_data_out_3 <- rbind(region_data_out_3, region_data_subset_3)
region_data_out_under5 <- region_data_under5[region_data_under5$num_regions <= 6,]
region_data_subset_under5 <- cbind(
  run_name = round_list,
  num_regions = rep(">6", num_rounds),
  freq_regions = freq_regions_rounds_under5,
  prop_regions = prop_regions_rounds_under5,
  region_color = rep(region_data_under5[region_data_under5$num_regions == 7, "region_color"][1], num_rounds)
)
region_data_out_under5 <- rbind(region_data_out_under5, region_data_subset_under5)

# set desired order for plotting
desired_order <- c(">6", "6", "5", "4", "3", "2", "1", "0")
desired_order_4plus <- c("7", "6", "5", "4", "3", "2", "1", "0")

# specify order of bars (from top to bottom)
region_data_out <-  region_data_out %>% arrange(factor(num_regions, levels = desired_order))
region_data_out$num_regions <- factor(region_data_out$num_regions, levels=desired_order)
region_data_gapped <-  region_data_gapped %>% arrange(factor(num_regions, levels = desired_order))
region_data_gapped$num_regions <- factor(region_data_gapped$num_regions, levels=desired_order)
region_data_out_not_gapped <-  region_data_out_not_gapped %>% arrange(factor(num_regions, levels = desired_order))
region_data_out_not_gapped$num_regions <- factor(region_data_out_not_gapped$num_regions, levels=desired_order)
region_data_out_3 <-  region_data_out_3 %>% arrange(factor(num_regions, levels = desired_order))
region_data_out_3$num_regions <- factor(region_data_out_3$num_regions, levels=desired_order)
region_data_4 <-  region_data_4 %>% arrange(factor(num_regions, levels = desired_order))
region_data_4$num_regions <- factor(region_data_4$num_regions, levels=desired_order)
region_data_5 <-  region_data_5 %>% arrange(factor(num_regions, levels = desired_order))
region_data_5$num_regions <- factor(region_data_5$num_regions, levels=desired_order)
region_data_out_under5 <-  region_data_out_under5 %>% arrange(factor(num_regions, levels = desired_order))
region_data_out_under5$num_regions <- factor(region_data_out_under5$num_regions, levels=desired_order)
region_data_6 <-  region_data_6 %>% arrange(factor(num_regions, levels = desired_order))
region_data_6$num_regions <- factor(region_data_6$num_regions, levels=desired_order)
region_data_7 <-  region_data_7 %>% arrange(factor(num_regions, levels = desired_order))
region_data_7$num_regions <- factor(region_data_7$num_regions, levels=desired_order)
region_data_8 <-  region_data_8 %>% arrange(factor(num_regions, levels = desired_order))
region_data_8$num_regions <- factor(region_data_8$num_regions, levels=desired_order)
region_data_4plus <-  region_data_4plus %>% arrange(factor(num_regions, levels = desired_order_4plus))
region_data_4plus$num_regions <- factor(region_data_4plus$num_regions, levels=desired_order_4plus)
region_data_5plus <-  region_data_5plus %>% arrange(factor(num_regions, levels = desired_order))
region_data_5plus$num_regions <- factor(region_data_5plus$num_regions, levels=desired_order)

# create bar plots of total overhang identity percent

regions_counts_plot <- ggplot(region_data_out, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_out$num_regions, values = region_data_out$region_color, labels = region_data_out$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot)
dev.off()

regions_counts_plot_gapped <- ggplot(region_data_gapped, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_gapped$num_regions, values = region_data_gapped$region_color, labels = region_data_gapped$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_gapped_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot_gapped)
dev.off()

regions_counts_plot_not_gapped <- ggplot(region_data_out_not_gapped, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_out_not_gapped$num_regions, values = region_data_out_not_gapped$region_color, labels = region_data_out_not_gapped$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_not_gapped_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot_not_gapped)
dev.off()

regions_counts_plot_3 <- ggplot(region_data_out_3, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_out_3$num_regions, values = region_data_out_3$region_color, labels = region_data_out_3$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_3_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot_3)
dev.off()

regions_counts_plot_4 <- ggplot(region_data_4, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_4$num_regions, values = region_data_4$region_color, labels = region_data_4$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_4_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot_4)
dev.off()

#regions_counts_plot_under5 <- ggplot(region_data_out_under5, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
#  geom_bar(position="stack", stat="identity") +
#  theme_classic(base_size = 16) +
#  scale_fill_manual(breaks = region_data_out_under5$num_regions, values = region_data_out_under5$region_color, labels = region_data_out_under5$num_regions) +
#  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
#  labs(fill = "Number of\nRegions") +
#  ylab("Proportion") +
#  xlab("Round")
# save the plot
#exportFile <- paste(out_dir, "/overhang_regions_under5_counts_total_chart.png", sep = "")
#png(exportFile, units="in", width=5, height=4, res=300)
#print(regions_counts_plot_under5)
#dev.off()

regions_counts_plot_5 <- ggplot(region_data_5, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_5$num_regions, values = region_data_5$region_color, labels = region_data_5$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_5_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot_5)
dev.off()

regions_counts_plot_6 <- ggplot(region_data_6, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_6$num_regions, values = region_data_6$region_color, labels = region_data_6$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_6_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot_6)
dev.off()

regions_counts_plot_7 <- ggplot(region_data_7, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_7$num_regions, values = region_data_7$region_color, labels = region_data_7$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_7_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot_7)
dev.off()

regions_counts_plot_8 <- ggplot(region_data_8, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_8$num_regions, values = region_data_8$region_color, labels = region_data_8$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_8_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot_8)
dev.off()

regions_counts_plot_4plus <- ggplot(region_data_4plus, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_4plus$num_regions, values = region_data_4plus$region_color, labels = region_data_4plus$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_4plus_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot_4plus)
dev.off()

regions_counts_plot_5plus <- ggplot(region_data_5plus, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = region_data_5plus$num_regions, values = region_data_5plus$region_color, labels = region_data_5plus$num_regions) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  labs(fill = "Number of\nRegions") +
  ylab("Proportion") +
  xlab("Round")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_5plus_counts_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(regions_counts_plot_5plus)
dev.off()

# create bar plot of total overhang identity percent with labels
#regions_counts_plot_perc <- ggplot(region_data_out, aes(fill=num_regions, y=as.numeric(prop_regions), x=as.character(run_name))) + 
#  geom_bar(position="stack", stat="identity") +
#  theme_classic(base_size = 16) +
#  scale_fill_manual(breaks = region_data_out$num_regions, values = region_data_out$region_color, labels = region_data_out$num_regions) +
#  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
#  geom_text(aes(label=paste0(sprintf("%1.1f", as.numeric(prop_regions)),"%")),
#            position=position_stack(vjust=0.5), size = 3, color = "white") +
#  labs(fill = "Number of\nRegions") +
#  ylab("Proportion") +
#  xlab("Round")
# save the plot
#exportFile <- paste(out_dir, "/overhang_regions_counts_total_chart_perc.png", sep = "")
#png(exportFile, units="in", width=5, height=4, res=300)
#print(regions_counts_plot_perc)
#dev.off()

# check number of regions for family peaks
complement_data[complement_data$sequence == gsub("U", "T", "GAAUGCUGCCAACCGUGCGGGCUAAUUGGCAGACUGAGCU"),"num_regions"][1]
complement_data[complement_data$sequence == gsub("U", "T", "CCUAGCUAGCGCUGACUAGGACAGAUGAGCGGCGGAACCA"),"num_regions"][1]
complement_data[complement_data$sequence == gsub("U", "T", "UUAGUGAAAUUGGUGCCCAAGCAGAGAAUUGGGAUAAAUC"),"num_regions"][1]
complement_data[complement_data$sequence == gsub("U", "T", "GAACCCUUAUCACAGUCGUGCGGAUUUGUAAGCCUAAGCG"),"num_regions"][1]
complement_data[complement_data$sequence == gsub("U", "T", "AGAGACCGUGAGCUUGCGGAAUGUUAGCAGAACAGAACUG"),"num_regions"][1]
complement_data[complement_data$sequence == gsub("U", "T", "AGCCACUGCGGAAGACCUUAAGAGGUGUAAUUGCUCACCC"),"num_regions"][1]
complement_data[complement_data$sequence == gsub("U", "T", "AAAAGUUUCGCUGAAUUGGACAGACCACCGCGUGAAGUGG"),"num_regions"][1]
complement_data[complement_data$sequence == gsub("U", "T", "CCGGUCUUAAGCCCCUGCGUUGCGGAAAUGCACGUUGCCC"),"num_regions"][1]
complement_data[complement_data$sequence == gsub("U", "T", "GACGGACGGUCGCGGUAACCUAUGACCAUGAGACGGAACA"),"num_regions"][1]
complement_data[complement_data$sequence == gsub("U", "T", "UGAUGAAUCGGCAUACGUGGGUCAGAGUCAUAGUGCGACA"),"num_regions"][1]

# check number of 3 regions for family peaks
complement_data[complement_data$sequence == gsub("U", "T", "GAAUGCUGCCAACCGUGCGGGCUAAUUGGCAGACUGAGCU"),"num_regions_3"][1]
complement_data[complement_data$sequence == gsub("U", "T", "CCUAGCUAGCGCUGACUAGGACAGAUGAGCGGCGGAACCA"),"num_regions_3"][1]
complement_data[complement_data$sequence == gsub("U", "T", "UUAGUGAAAUUGGUGCCCAAGCAGAGAAUUGGGAUAAAUC"),"num_regions_3"][1]
complement_data[complement_data$sequence == gsub("U", "T", "GAACCCUUAUCACAGUCGUGCGGAUUUGUAAGCCUAAGCG"),"num_regions_3"][1]
complement_data[complement_data$sequence == gsub("U", "T", "AGAGACCGUGAGCUUGCGGAAUGUUAGCAGAACAGAACUG"),"num_regions_3"][1]
complement_data[complement_data$sequence == gsub("U", "T", "AGCCACUGCGGAAGACCUUAAGAGGUGUAAUUGCUCACCC"),"num_regions_3"][1]
complement_data[complement_data$sequence == gsub("U", "T", "AAAAGUUUCGCUGAAUUGGACAGACCACCGCGUGAAGUGG"),"num_regions_3"][1]
complement_data[complement_data$sequence == gsub("U", "T", "CCGGUCUUAAGCCCCUGCGUUGCGGAAAUGCACGUUGCCC"),"num_regions_3"][1]
complement_data[complement_data$sequence == gsub("U", "T", "GACGGACGGUCGCGGUAACCUAUGACCAUGAGACGGAACA"),"num_regions_3"][1]
complement_data[complement_data$sequence == gsub("U", "T", "UGAUGAAUCGGCAUACGUGGGUCAGAGUCAUAGUGCGACA"),"num_regions_3"][1]

# check number of > 4 regions for family peaks
complement_data[complement_data$sequence == gsub("U", "T", "GAAUGCUGCCAACCGUGCGGGCUAAUUGGCAGACUGAGCU"),"num_regions_4plus"][1]
complement_data[complement_data$sequence == gsub("U", "T", "CCUAGCUAGCGCUGACUAGGACAGAUGAGCGGCGGAACCA"),"num_regions_4plus"][1]
complement_data[complement_data$sequence == gsub("U", "T", "UUAGUGAAAUUGGUGCCCAAGCAGAGAAUUGGGAUAAAUC"),"num_regions_4plus"][1]
complement_data[complement_data$sequence == gsub("U", "T", "GAACCCUUAUCACAGUCGUGCGGAUUUGUAAGCCUAAGCG"),"num_regions_4plus"][1]
complement_data[complement_data$sequence == gsub("U", "T", "AGAGACCGUGAGCUUGCGGAAUGUUAGCAGAACAGAACUG"),"num_regions_4plus"][1]
complement_data[complement_data$sequence == gsub("U", "T", "AGCCACUGCGGAAGACCUUAAGAGGUGUAAUUGCUCACCC"),"num_regions_4plus"][1]
complement_data[complement_data$sequence == gsub("U", "T", "AAAAGUUUCGCUGAAUUGGACAGACCACCGCGUGAAGUGG"),"num_regions_4plus"][1]
complement_data[complement_data$sequence == gsub("U", "T", "CCGGUCUUAAGCCCCUGCGUUGCGGAAAUGCACGUUGCCC"),"num_regions_4plus"][1]
complement_data[complement_data$sequence == gsub("U", "T", "GACGGACGGUCGCGGUAACCUAUGACCAUGAGACGGAACA"),"num_regions_4plus"][1]
complement_data[complement_data$sequence == gsub("U", "T", "UGAUGAAUCGGCAUACGUGGGUCAGAGUCAUAGUGCGACA"),"num_regions_4plus"][1]
