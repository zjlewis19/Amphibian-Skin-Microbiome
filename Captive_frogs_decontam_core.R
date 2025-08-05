##decontam and phyloseq on captive frog 16S data
library(phyloseq)
library(tidyverse)
library(readxl)
library(decontam)
library(Biostrings)


setwd("/Users/zachlewis/Desktop/Frog/QMUL/Captive_Frogs")

table <- read_tsv("captive_frogs_predecontam.txt") %>%
  column_to_rownames("...1")

metadata <- read_tsv("Captive.Frog.MappingFile.txt") %>%
  filter(SampleID != "NA") %>%
  filter(SampleID != "BO1") %>%
  filter(SampleID != "BO9") %>%
  column_to_rownames("SampleID") %>%
  rename(Sample_Or_Control = "Sample_or_Control")
  
samp_data <- sample_data(metadata)


fasta <- readDNAStringSet("dna-sequences.fasta")

tax <- read_tsv("taxonomy.tsv") %>%
  column_to_rownames("FeatureID")

OTU = otu_table(table, taxa_are_rows = TRUE)
taxonomy <- tax_table(as.matrix(tax))
refseqs <- refseq(fasta)
pre.decontam <- phyloseq(OTU, taxonomy, samp_data, refseqs)

##decontam
##visualizing library size 
df <- as.data.frame(sample_data(pre.decontam)) # Put sample_data into a ggplot-friendly data.frame
df$LibrarySize <- sample_sums(pre.decontam) #generate a library size column
df <- df[order(df$LibrarySize),] #order by library size
df$Index <- seq(nrow(df)) #set an x value 1 per row, in library size order to plot easier
ggplot(data=df, aes(x=Index, y=LibrarySize, color=Sample_or_Control)) + 
  geom_point() + scale_y_continuous(limits=c(0,100000)) ##graph it
##yofee

#first, create a logical vector identifying negatives:
sample_data(pre.decontam)$is.neg <- sample_data(pre.decontam)$Sample_or_Control == "Control"

#now run the contaminant identifier
isContam.prev05 <- isContaminant(pre.decontam, method ='prevalence', neg='is.neg', threshold=0.5)
head(isContam.prev05)
table(isContam.prev05$contaminant)

##116 contaminants

##make a phyloseq object of presence/absence in neg cotrols and true samples
captive_frog_decotammed.pa <- transform_sample_counts(pre.decontam, function(abund) 1*(abund>0)) ##transforming by abundance >0
captive_frog_decotammed.pa.neg <- prune_samples(sample_data(captive_frog_decotammed.pa)$Sample_or_Control == "Control", captive_frog_decotammed.pa) #grab negs
captive_frog_decotammed.pa.pos <- prune_samples(sample_data(captive_frog_decotammed.pa)$Sample_or_Control == "Sample", captive_frog_decotammed.pa) #grab pos'

# Make data.frame and plot of prevalence in positive and negative samples
df.captive_frog_decotammed.pa <- data.frame(captive_frog_decotammed.pos=taxa_sums(captive_frog_decotammed.pa.pos), captive_frog_decotammed.neg=taxa_sums(captive_frog_decotammed.pa.neg),
                                            contaminant=isContam.prev05$contaminant)
ggplot(data=df.captive_frog_decotammed.pa, aes(x=captive_frog_decotammed.neg, y=captive_frog_decotammed.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")

##looks solid. All contaminants have 100% prev in the negatives

#make a decontammed phyloseq object
captive.frogs.decontammed <- prune_taxa(!isContam.prev05$contaminant, pre.decontam)

#start with asv analyses
captive_rel <- transform_sample_counts(captive.frogs.decontammed, 
                                       function(x) x / sum(x)) %>%
  subset_taxa(Family != "Mitochondria") %>%
  subset_taxa(Order!= "Chloroplast")

sample_data(captive_rel)$Cage <- as.character(sample_data(captive_rel)$Cage)

bray.ord <- ordinate(captive_rel, method = "PCoA", distance = "bray")

plot_ordination(captive_rel, bray.ord, type = "samples", 
                color = "Species", shape = "Cage") + 
  theme_bw() + 
  geom_point(size=3) 

##subsetting to bombina and variegata. This data set will, in the future, 
##require analyis wrt cage vs. skin, cage/species, cage effects

bv_frog <- subset_samples(captive_rel, Species %in% c("B. bombina", "B. variegata"))

bv_metadata <- as(sample_data(bv_frog), "data.frame")

bv_frog_absolute <- subset_samples(captive.frogs.decontammed, Species %in% c("B. bombina", "B. variegata"))

##alpha diversity
alpha_meas = c("Observed", "Shannon")
alpha_p <- plot_richness(bv_frog_absolute, "Species","Species", 
                         measures = alpha_meas)
alpha_p

alpha_frame <- alpha_p$data[, c("Species", "variable", "samples", "value")]
write.csv(alpha_frame, "captive.alpha.diversity.csv")

##clean up the taxonomy table
tax <- as.data.frame(tax_table(bv_frog))

sum(is.na(tax$Genus))

#renames "NAs" to the f__ + family 
tax$Genus_clean <- ifelse(
  is.na(tax$Genus) | tax$Genus == "" | tax$Genus == "uncultured",
  paste0("f__", tax$Family),
  tax$Genus
)

#put the new cleaned column and replace the old one
tax_table(bv_frog)[, "Genus"] <- tax$Genus_clean

##agglomerate to genus
bv_frog_genus <- tax_glom(bv_frog, taxrank = "Genus")

##start splitting for core analysis
bombina <- bv_frog_genus %>%
  subset_samples(Species == "B. bombina")
variegata <- bv_frog_genus %>%
  subset_samples(Species == "B. variegata")

##0.1% abund, 60% prev
variegata_core <- filter_taxa(variegata, function(x) sum(x > 0.001) >= (0.6 * length(x)), TRUE)
variegata_core_rel <- transform_sample_counts(variegata_core, 
                                              function(x) x / sum(x))

plot_bar(variegata_core_rel, fill = "Phylum") 
plot_bar(variegata_core_rel, fill = "Genus") ##28 taxa. 

bombina_core <- filter_taxa(bombina, function(x) sum(x > 0.001) >= (0.6 * length(x)), TRUE)
bombina_core_rel <- transform_sample_counts(bombina_core, 
                                              function(x) x / sum(x))

plot_bar(bombina_core_rel, fill = "Phylum") 
plot_bar(bombina_core_rel, fill = "Genus") ##many taxa

##t20 filtering
bombina_genus_abund <- taxa_sums(bombina_core_rel)
bombina_top_genera <- names(sort(bombina_genus_abund, decreasing = TRUE))[1:20]

#everything else is "other"
bombina_t20_tax <- as.data.frame(tax_table(bombina_core_rel))
bombina_t20_tax$Genus <- ifelse(taxa_names(bombina_core_rel) %in% bombina_top_genera, bombina_t20_tax$Genus, 
                                "Other") #labels everything in bombina tax table "Other" if it doesn't appear in bombina_top_genera

#new t20 physeq Replace tax_table
bombina_t20_core_rel <- merge_phyloseq(tax_table(as.matrix(bombina_t20_tax)),
                                       otu_table(bombina_core_rel), 
                                       sample_data(bombina_core_rel))

plot_bar(bombina_t20_core_rel, fill = "Genus") + 
  facet_wrap(~ Species, scales = "free_x") + ggtitle("Bombina, 60%p 0.1%ab")



##converting to top 20 taxa
variegata_genus_abund <- taxa_sums(variegata_core_rel)
variegata_top_genera <- names(sort(variegata_genus_abund, decreasing = TRUE))[1:20]

#everything else is "other"
variegata_t20_tax <- as.data.frame(tax_table(variegata_core_rel))
variegata_t20_tax$Genus <- ifelse(taxa_names(variegata_core_rel) %in% variegata_top_genera, variegata_t20_tax$Genus, "Other")

#new t20 physeq Replace tax_table
variegata_t20_core_rel <- merge_phyloseq(tax_table(as.matrix(variegata_t20_tax)), 
                                         otu_table(variegata_core_rel), 
                                         sample_data(variegata_core_rel))

plot_bar(variegata_t20_core_rel, fill = "Genus") + 
  facet_wrap(~ Species, scales = "free_x") + 
  ggtitle("Variegata, 60%p 0.1%ab")




