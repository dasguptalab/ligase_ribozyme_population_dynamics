#!/usr/bin/env Rscript

# created by: Elizabeth Brooks

# R script to create overhang conservation plots
# usage: 07_family_overhang_conservation.R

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
out_dir <- "/Users/bamflappy/PfrenderLab/RNA_evolution/outputs/tables_and_figures/families_overhang_conservation_above2"
dir.create(out_dir, showWarnings = FALSE)

# read in identity data
identityFile <- "/Users/bamflappy/PfrenderLab/RNA_evolution/outputs/13b_overhang_conservation_above2/overhang_data_wobble.csv"
complement_data_rounds <- read.csv(identityFile)

# read in family data
familyFile <- "/Users/bamflappy/PfrenderLab/RNA_evolution/outputs/tables_and_figures/F4A_family_base_conservation_above2_r8_unique/family_sequences.csv"
family_data <- read.csv(familyFile)

# add complement data
complement_data_family <- merge(complement_data_rounds, family_data, by = "sequence")

# remove unnecessary columns
complement_data_family <- subset(complement_data_family, select = -c(run_name.y, sequence_ID.y, counts.y, counts_run_name.y))

# re-name columns
names(complement_data_family)[names(complement_data_family) %in% c("run_name.x", "sequence_ID.x", "counts.x", "counts_run_name.x")] <- c("run_name", "sequence_ID", "counts", "counts_run_name")

# replace NAs with zeros
complement_data_family[is.na(complement_data_family)] <- 0
#complement_data_rounds[is.na(complement_data_rounds)] <- 0

# subset to round 8 data
complement_data_family <- complement_data_family[complement_data_family$run_name == 8,]

# copy data frame for later plotting
complement_data <- complement_data_family
#complement_data <- complement_data_rounds

# replace 0's through 4's with <5
#complement_data[complement_data$tag == 0, "tag"] <- "<5"
#complement_data[complement_data$tag == 2, "tag"] <- "<5"
#complement_data[complement_data$tag == 3, "tag"] <- "<5"
#complement_data[complement_data$tag == 4, "tag"] <- "<5"

# vectors of bins (total, consecutive, gaped)
#tag_bins <- unique(complement_data$tag)
#tag_bins <- c("<5", "5", "3_3", "6", "4_3", "3_4", "7", "8")
tag_bins <- c("0", "2", "3", "4", "5", "3_3", "6", "4_3", "3_4", "7", "8")

# set data lengths
data_length <- length(tag_bins)

# list of family IDs
fam_list <- unique(complement_data$family_ID)

# initialize data frame for identity bin counts
complement_counts_sorted <- data.frame(
  family_ID = rep(NA, data_length),
  tag = rep(NA, data_length),
  counts = rep(NA, data_length),
  counts_unique = rep(NA, data_length),
  frac_abundance = rep(NA, data_length),
  frac_abundance_unique = rep(NA, data_length)
)
complement_counts_out <- data.frame()

# loop over each family
for (fam_num in min(fam_list):max(fam_list)) {
  # loop over tag bins
  for (bin_index in 1:data_length) {
    # retrieve current tag
    cur_tag <- tag_bins[bin_index]
    # add family ID
    complement_counts_sorted$family_ID[bin_index] <- fam_num
    # add tag
    complement_counts_sorted$tag[bin_index] <- cur_tag
    # set the number of unique sequences
    seq_data_length <- nrow(complement_data[complement_data$family_ID == fam_num,])
    # add overhang complement counts
    complement_counts_sorted$counts[bin_index] <- sum(complement_data[complement_data$tag == cur_tag & complement_data$family_ID == fam_num, "counts"])
    # add overhang complement unique counts
    complement_counts_sorted$counts_unique[bin_index] <- nrow(complement_data[complement_data$tag == cur_tag & complement_data$family_ID == fam_num,])
    # add fraction abundance
    complement_counts_sorted$frac_abundance_unique[bin_index] <- complement_counts_sorted$counts_unique[bin_index]/seq_data_length
    complement_counts_sorted$frac_abundance[bin_index] <- complement_counts_sorted$counts[bin_index]/quality[fam_num]
    #complement_counts_sorted$frac_abundance[bin_index] <- complement_counts_sorted$counts[bin_index]/above_two_reads[fam_num]
  }
  # add current run data
  complement_counts_out <- rbind(complement_counts_out, complement_counts_sorted)
}

# add percent counts
complement_counts_out$perc_abundance_unique <- 100*complement_counts_out$frac_abundance_unique
complement_counts_out$perc_abundance <- 100*complement_counts_out$frac_abundance

# export data
write.csv(complement_counts_out, file = paste(out_dir, "/", "families_overhang_conservation_wobble.csv", sep = ""), row.names = FALSE, quote = FALSE)

# get lists of tags
#tag_list <- unique(complement_counts_out$tag)
#tag_list <- c("8", "7", "4_3", "3_4", "6", "3_3", "5", "<5")
tag_list <- c("8", "7", "4_3", "3_4", "6", "3_3", "5", "4", "3", "2", "0")

# add mapping table
identity_mappings <- data.frame(
  tag = tag_list,
  #colors = safe_colors[1:8]
  colors = safe_colors[1:11]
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
complement_counts_total$tag <- factor(complement_counts_total$tag, levels = tag_list)

# set order of family IDs for plotting
desired_order <- seq(1, 10)

## plots using sequencing read counts

# create bar plot of total overhang identity percent
base_counts_plot <- ggplot(complement_counts_total, aes(fill=tag, y=perc_abundance_unique, x=as.character(family_ID))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = unique(complement_counts_total$tag), values = unique(complement_counts_total$colors), labels = unique(complement_counts_total$tag)) +
  #scale_y_continuous(labels = function(x) paste0(x, "%")) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  scale_x_discrete(limits = desired_order) +
  labs(fill = "Complementarity") +
  ylab("Proportion") +
  xlab("Family")
# save the plot
exportFile <- paste(out_dir, "/overhang_percent_abundance_unique_total_chart.png", sep = "")
png(exportFile, units="in", width=5, height=4, res=300)
print(base_counts_plot)
dev.off()

# create bar plot of total overhang identity percent
base_counts_plot <- ggplot(complement_counts_total, aes(fill=tag, y=perc_abundance_unique, x=as.character(family_ID))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  theme(panel.background = element_rect(fill = 'black')) +
  scale_fill_manual(breaks = unique(complement_counts_total$tag), values = unique(complement_counts_total$colors), labels = unique(complement_counts_total$tag)) +
  #scale_y_continuous(labels = function(x) paste0(x, "%")) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  geom_text(aes(label=paste0(sprintf("%1.1f", perc_abundance_unique),"%")),
            position=position_stack(vjust=0.5), size = 3, color = "white") +
  scale_x_discrete(limits = desired_order) +
  labs(fill = "Complementarity") +
  ylab("Proportion") +
  xlab("Family")
# save the plot
exportFile <- paste(out_dir, "/overhang_percent_abundance_unique_total_chart_perc.png", sep = "")
png(exportFile, units="in", width=6, height=4, res=300)
print(base_counts_plot)
dev.off()

# export data
write.csv(complement_counts_sorted, file = paste(out_dir, "/overhang_conservation_wobble.csv", sep = ""), row.names = FALSE, quote = FALSE)
write.csv(complement_counts_total, file = paste(out_dir, "/overhang_conservation_wobble_total.csv", sep = ""), row.names = FALSE, quote = FALSE)

# setup family size list
family_sizes <- NA
for (fam_num in 1:10) {
  family_sizes[fam_num] <- sum(family_data[family_data$family_ID == fam_num, "counts"])
}

# remove overhang matches of 2
complement_data$all_identities_3plus <- str_remove_all(complement_data$all_identities, "25")
complement_data$all_tags_3plus <- str_remove_all(complement_data$all_tags, "2")
complement_data$all_identities_3plus <- gsub("(.)\\1+", "\\1", complement_data$all_identities_3plus)
complement_data$all_tags_3plus <- gsub("(.)\\1+", "\\1", complement_data$all_tags_3plus)
complement_data$all_identities_3plus <- sub("^;", "", complement_data$all_identities_3plus)
complement_data$all_tags_3plus <- sub("^;", "", complement_data$all_tags_3plus)

# initialize data column
complement_data$num_regions <- NA
complement_data$num_regions_3 <- NA
complement_data$num_regions_4 <- NA
complement_data$num_regions_5 <- NA
complement_data$num_regions_6 <- NA
complement_data$num_regions_7 <- NA
complement_data$num_regions_8 <- NA

# count number of complementary regions
complement_data$num_regions <- str_count(complement_data$all_identities_3plus,";")+1
complement_data$num_regions_3 <- str_count(complement_data$all_identities_3plus,"37.5")
complement_data$num_regions_4 <- str_count(complement_data$all_identities_3plus,"50")
complement_data$num_regions_5 <- str_count(complement_data$all_identities_3plus,"62.5")
complement_data$num_regions_6 <- str_count(complement_data$all_identities_3plus,"75")
complement_data$num_regions_7 <- str_count(complement_data$all_identities_3plus,"87.5")
complement_data$num_regions_8 <- str_count(complement_data$all_identities_3plus,"10")

# update for no matches
complement_data[complement_data$all_identities_3plus == 0, "num_regions"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_3"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_4"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_5"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_6"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_7"] <- 0
complement_data[complement_data$all_identities_3plus == 0, "num_regions_8"] <- 0

# get min number of regions 
min_regions <- min(complement_data$num_regions, na.rm = TRUE)
min_regions_3 <- min(complement_data$num_regions_3, na.rm = TRUE)
min_regions_4 <- min(complement_data$num_regions_4, na.rm = TRUE)
min_regions_5 <- min(complement_data$num_regions_5, na.rm = TRUE)
min_regions_6 <- min(complement_data$num_regions_6, na.rm = TRUE)
min_regions_7 <- min(complement_data$num_regions_7, na.rm = TRUE)
min_regions_8 <- min(complement_data$num_regions_8, na.rm = TRUE)

# get max number of regions 
max_regions <- max(complement_data$num_regions, na.rm = TRUE)
max_regions_3 <- max(complement_data$num_regions_3, na.rm = TRUE)
max_regions_4 <- max(complement_data$num_regions_4, na.rm = TRUE)
max_regions_5 <- max(complement_data$num_regions_5, na.rm = TRUE)
max_regions_6 <- max(complement_data$num_regions_6, na.rm = TRUE)
max_regions_7 <- max(complement_data$num_regions_7, na.rm = TRUE)
max_regions_8 <- max(complement_data$num_regions_8, na.rm = TRUE)

# setup data lengths
num_fams <- 10
min_fam <- 1
data_length <- (max_regions)*num_fams
data_length_3 <- (max_regions_3+1)*num_fams
data_length_4 <- (max_regions_4+1)*num_fams
data_length_5 <- (max_regions_5+1)*num_fams
data_length_6 <- (max_regions_6+1)*num_fams
data_length_7 <- (max_regions_7+1)*num_fams
data_length_8 <- (max_regions_8+1)*num_fams

# determine the frequency of the numbers of regions
region_data <- data.frame(
  family_ID = rep(seq(min_rounds, num_fams), (max_regions)),
  num_regions = c(rep(seq(min_regions, max_regions), each = num_fams)),
  num_seqs = rep(0, data_length),
  prop = rep(0, data_length),
  region_color = rep(0, data_length) 
)
region_data_3 <- data.frame(
  family_ID = rep(seq(min_rounds, num_fams), (max_regions_3+1)),
  num_regions = c(rep(seq(min_regions_3, max_regions_3), each = num_fams)),
  num_seqs = rep(NA, data_length_3),
  prop = rep(NA, data_length_3),
  region_color = rep(NA, data_length_3) 
)
region_data_4 <- data.frame(
  family_ID = rep(seq(min_rounds, num_fams), (max_regions_4)+1),
  num_regions = c(rep(seq(min_regions_4, max_regions_4), each = num_fams)),
  num_seqs = rep(NA, data_length_4),
  prop = rep(NA, data_length_4),
  region_color = rep(NA, data_length_4) 
)
region_data_5 <- data.frame(
  family_ID = rep(seq(min_rounds, num_fams), (max_regions_5+1)),
  num_regions = c(rep(seq(min_regions_5, max_regions_5), each = num_fams)),
  num_seqs = rep(NA, data_length_5),
  prop = rep(NA, data_length_5),
  region_color = rep(NA, data_length_5) 
)
region_data_6 <- data.frame(
  family_ID = rep(seq(min_rounds, num_fams), (max_regions_6+1)),
  num_regions = c(rep(seq(min_regions_6, max_regions_6), each = num_fams)),
  num_seqs = rep(NA, data_length_6),
  prop = rep(NA, data_length_6),
  region_color = rep(NA, data_length_6) 
)
region_data_7 <- data.frame(
  family_ID = rep(seq(min_rounds, num_fams), (max_regions_7+1)),
  num_regions = c(rep(seq(min_regions_7, max_regions_7), each = num_fams)),
  num_seqs = rep(NA, data_length_7),
  prop = rep(NA, data_length_7),
  region_color = rep(NA, data_length_7) 
)
region_data_8 <- data.frame(
  family_ID = rep(seq(min_rounds, num_fams), (max_regions_8+1)),
  num_regions = c(rep(seq(min_regions_8, max_regions_8), each = num_fams)),
  num_seqs = rep(NA, data_length_8),
  prop = rep(NA, data_length_8),
  region_color = rep(NA, data_length_8) 
)

# loop over each family
for (fam_num in 1:10) {
  # set the number of unique sequences
  seq_data_length <- nrow(complement_data[complement_data$family_ID == fam_num,])
  # loop over each number of regions
  for (region_num in min_regions:max_regions) {
    #region_data[region_data$family_ID == fam_num & region_data$num_regions == region_num, "counts"] <- sum(complement_data[complement_data$family_ID == fam_num & complement_data$num_regions == region_num,"counts"])
    region_data[region_data$family_ID == fam_num & region_data$num_regions == region_num, "num_seqs"] <- nrow(complement_data[complement_data$family_ID == fam_num & complement_data$num_regions == region_num,])
    #region_data[region_data$family_ID == fam_num & region_data$num_regions == region_num, "freq"] <- region_data[region_data$family_ID == fam_num & region_data$num_regions == region_num, "counts"]/family_sizes[fam_num]*100
    region_data[region_data$family_ID == fam_num & region_data$num_regions == region_num, "prop"] <- region_data[region_data$family_ID == fam_num & region_data$num_regions == region_num, "num_seqs"]/seq_data_length*100
    region_data[region_data$family_ID == fam_num & region_data$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5], safe_colors[4], safe_colors[3], safe_colors[2])[region_num+1]
  }
  # loop over each number of 3 regions
  for (region_num in min_regions_3:max_regions_3) {
    region_data_3[region_data_3$family_ID == fam_num & region_data_3$num_regions == region_num, "num_seqs"] <- nrow(complement_data[complement_data$family_ID == fam_num & complement_data$num_regions_3 == region_num,])
    region_data_3[region_data_3$family_ID == fam_num & region_data_3$num_regions == region_num, "prop"] <- region_data_3[region_data_3$family_ID == fam_num & region_data_3$num_regions == region_num, "num_seqs"]/seq_data_length*100
    region_data_3[region_data_3$family_ID == fam_num & region_data_3$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5], safe_colors[4], safe_colors[3])[region_num+1]
  }
  # loop over each number of 4 regions
  for (region_num in min_regions_4:max_regions_4) {
    region_data_4[region_data_4$family_ID == fam_num & region_data_4$num_regions == region_num, "num_seqs"] <- nrow(complement_data[complement_data$family_ID == fam_num & complement_data$num_regions_4 == region_num,])
    region_data_4[region_data_4$family_ID == fam_num & region_data_4$num_regions == region_num, "prop"] <- region_data_4[region_data_4$family_ID == fam_num & region_data_4$num_regions == region_num, "num_seqs"]/seq_data_length*100
    region_data_4[region_data_4$family_ID == fam_num & region_data_4$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5], safe_colors[4], safe_colors[3])[region_num+1]
  }
  # loop over each number of 5 regions
  for (region_num in min_regions_5:max_regions_5) {
    region_data_5[region_data_5$family_ID == fam_num & region_data_5$num_regions == region_num, "num_seqs"] <- nrow(complement_data[complement_data$family_ID == fam_num & complement_data$num_regions_5 == region_num,])
    region_data_5[region_data_5$family_ID == fam_num & region_data_5$num_regions == region_num, "prop"] <- region_data_5[region_data_5$family_ID == fam_num & region_data_5$num_regions == region_num, "num_seqs"]/seq_data_length*100
    region_data_5[region_data_5$family_ID == fam_num & region_data_5$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5], safe_colors[4], safe_colors[3])[region_num+1]
  }
  # loop over each number of 6 regions
  for (region_num in min_regions_6:max_regions_6) {
    region_data_6[region_data_6$family_ID == fam_num & region_data_6$num_regions == region_num, "num_seqs"] <- nrow(complement_data[complement_data$family_ID == fam_num & complement_data$num_regions_6 == region_num,])
    region_data_6[region_data_6$family_ID == fam_num & region_data_6$num_regions == region_num, "prop"] <- region_data_6[region_data_6$family_ID == fam_num & region_data_6$num_regions == region_num, "num_seqs"]/seq_data_length*100
    region_data_6[region_data_6$family_ID == fam_num & region_data_6$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5], safe_colors[4], safe_colors[3])[region_num+1]
  }
  # loop over each number of 7 regions
  for (region_num in min_regions_7:max_regions_7) {
    region_data_7[region_data_7$family_ID == fam_num & region_data_7$num_regions == region_num, "num_seqs"] <- nrow(complement_data[complement_data$family_ID == fam_num & complement_data$num_regions_7 == region_num,])
    region_data_7[region_data_7$family_ID == fam_num & region_data_7$num_regions == region_num, "prop"] <- region_data_7[region_data_7$family_ID == fam_num & region_data_7$num_regions == region_num, "num_seqs"]/seq_data_length*100
    region_data_7[region_data_7$family_ID == fam_num & region_data_7$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5], safe_colors[4], safe_colors[3])[region_num+1]
  }
  # loop over each number of 8 regions
  for (region_num in min_regions_8:max_regions_8) {
    region_data_8[region_data_8$family_ID == fam_num & region_data_8$num_regions == region_num, "num_seqs"] <- nrow(complement_data[complement_data$family_ID == fam_num & complement_data$num_regions_8 == region_num,])
    region_data_8[region_data_8$family_ID == fam_num & region_data_8$num_regions == region_num, "prop"] <- region_data_8[region_data_8$family_ID == fam_num & region_data_8$num_regions == region_num, "num_seqs"]/seq_data_length*100
    region_data_8[region_data_8$family_ID == fam_num & region_data_8$num_regions == region_num, "region_color"] <- c(safe_colors[6], "#D55E00", "#0072B2", "#CC79A7", "#F0E442", "#009E73", "#56B4E9", safe_colors[5], safe_colors[4], safe_colors[3])[region_num+1]
  }
}

# set desired order for plotting
desired_order_regions <- c("10", "9", "8", "7", "6", "5", "4", "3", "2", "1", "0")

# specify order of bars (from top to bottom)
region_data <-  region_data %>% arrange(factor(num_regions, levels = desired_order_regions))
region_data$num_regions <- factor(region_data$num_regions, levels=desired_order_regions)
region_data_3 <-  region_data_3 %>% arrange(factor(num_regions, levels = desired_order_regions))
region_data_3$num_regions <- factor(region_data_3$num_regions, levels=desired_order_regions)
region_data_4 <-  region_data_4 %>% arrange(factor(num_regions, levels = desired_order_regions))
region_data_4$num_regions <- factor(region_data_4$num_regions, levels=desired_order_regions)
region_data_5 <-  region_data_5 %>% arrange(factor(num_regions, levels = desired_order_regions))
region_data_5$num_regions <- factor(region_data_5$num_regions, levels=desired_order_regions)
region_data_6 <-  region_data_6 %>% arrange(factor(num_regions, levels = desired_order_regions))
region_data_6$num_regions <- factor(region_data_6$num_regions, levels=desired_order_regions)
region_data_7 <-  region_data_7 %>% arrange(factor(num_regions, levels = desired_order_regions))
region_data_7$num_regions <- factor(region_data_7$num_regions, levels=desired_order_regions)
region_data_8 <-  region_data_8 %>% arrange(factor(num_regions, levels = desired_order_regions))
region_data_8$num_regions <- factor(region_data_8$num_regions, levels=desired_order_regions)

# create plots of total overhang identity

regions_counts_plot <- ggplot(region_data, aes(fill=num_regions, y=prop, x=as.character(family_ID))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = unique(region_data$num_regions), values = unique(region_data$region_color), labels = unique(region_data$num_regions)) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  scale_x_discrete(limits = as.character(desired_order)) +
  labs(fill = "Number of Regions") +
  ylab("Proportion") +
  xlab("Family")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_counts_families.png", sep = "")
png(exportFile, units="in", width=5.5, height=4, res=300)
print(regions_counts_plot)
dev.off()

regions_counts_3_plot <- ggplot(region_data_3, aes(fill=num_regions, y=prop, x=as.character(family_ID))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = unique(region_data_3$num_regions), values = unique(region_data_3$region_color), labels = unique(region_data_3$num_regions)) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  scale_x_discrete(limits = as.character(desired_order)) +
  labs(fill = "Number of Regions") +
  ylab("Proportion") +
  xlab("Family")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_counts_3_families.png", sep = "")
png(exportFile, units="in", width=5.5, height=4, res=300)
print(regions_counts_3_plot)
dev.off()

regions_counts_4_plot <- ggplot(region_data_4, aes(fill=num_regions, y=prop, x=as.character(family_ID))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = unique(region_data_4$num_regions), values = unique(region_data_4$region_color), labels = unique(region_data_4$num_regions)) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  scale_x_discrete(limits = as.character(desired_order)) +
  labs(fill = "Number of Regions") +
  ylab("Proportion") +
  xlab("Family")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_counts_4_families.png", sep = "")
png(exportFile, units="in", width=5.5, height=4, res=300)
print(regions_counts_4_plot)
dev.off()

regions_counts_5_plot <- ggplot(region_data_5, aes(fill=num_regions, y=prop, x=as.character(family_ID))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = unique(region_data_5$num_regions), values = unique(region_data_5$region_color), labels = unique(region_data_5$num_regions)) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  scale_x_discrete(limits = as.character(desired_order)) +
  labs(fill = "Number of Regions") +
  ylab("Proportion") +
  xlab("Family")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_counts_5_families.png", sep = "")
png(exportFile, units="in", width=5.5, height=4, res=300)
print(regions_counts_5_plot)
dev.off()

regions_counts_6_plot <- ggplot(region_data_6, aes(fill=num_regions, y=prop, x=as.character(family_ID))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = unique(region_data_6$num_regions), values = unique(region_data_6$region_color), labels = unique(region_data_6$num_regions)) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  scale_x_discrete(limits = as.character(desired_order)) +
  labs(fill = "Number of Regions") +
  ylab("Proportion") +
  xlab("Family")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_counts_6_families.png", sep = "")
png(exportFile, units="in", width=5.5, height=4, res=300)
print(regions_counts_6_plot)
dev.off()

regions_counts_7_plot <- ggplot(region_data_7, aes(fill=num_regions, y=prop, x=as.character(family_ID))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = unique(region_data_7$num_regions), values = unique(region_data_7$region_color), labels = unique(region_data_7$num_regions)) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  scale_x_discrete(limits = as.character(desired_order)) +
  labs(fill = "Number of Regions") +
  ylab("Proportion") +
  xlab("Family")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_counts_7_families.png", sep = "")
png(exportFile, units="in", width=5.5, height=4, res=300)
print(regions_counts_7_plot)
dev.off()

regions_counts_8_plot <- ggplot(region_data_8, aes(fill=num_regions, y=prop, x=as.character(family_ID))) + 
  geom_bar(position="stack", stat="identity") +
  theme_classic(base_size = 16) +
  scale_fill_manual(breaks = unique(region_data_8$num_regions), values = unique(region_data_8$region_color), labels = unique(region_data_8$num_regions)) +
  guides(y = guide_axis(cap = "upper")) +#, x = guide_axis(cap = "upper")) +
  scale_x_discrete(limits = as.character(desired_order)) +
  labs(fill = "Number of Regions") +
  ylab("Proportion") +
  xlab("Family")
# save the plot
exportFile <- paste(out_dir, "/overhang_regions_counts_8_families.png", sep = "")
png(exportFile, units="in", width=5.5, height=4, res=300)
print(regions_counts_8_plot)
dev.off()
