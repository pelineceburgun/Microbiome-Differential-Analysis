install.packages("tidyverse")

library(phyloseq)
library(microbiome)
library(tidyverse)

#peerj verisini yükleme
data(peerj32) 
phy <- peerj32$phyloseq


#Taksonomik seviyeyi seçme
phy_genus <- tax_glom(phy, taxrank = "Genus", NArm = TRUE)

#Relative abnundance + CSV
phy_rel <- transform_sample_counts(phy_genus, function(x) x / sum(x) * 100)

otu <- as.data.frame(t(otu_table(phy_rel)))
otu$SampleID <- rownames(otu)


rel_df <- otu %>% 
  pivot_longer(cols = -SampleID, names_to = "Genus", values_to = "Percent")

write.csv(rel_df, "relative_abundance_genus.csv", row.names = FALSE)

#Barplot
plot_bar(phy_rel, fill = "Genus") + theme_bw()

#Alpha diversity(Observed,Shannon,Simpson)
alpha <- estimate_richness(phy_genus, measures = c("Observed","Shannon","Simpson"))
alpha$SampleID <- rownames(alpha)

meta <- data.frame(sample_data(phy_genus))
alpha2 <- cbind(alpha, meta)

ggplot(alpha2, aes(x = group, y = Shannon)) + 
  geom_boxplot() + geom_jitter(width = 0.2)

wilcox.test(Shannon ~ group, data = alpha2)

#Beta Diversity(Bray-Curtis+PcoA+Permanova)
library(vegan)
dist_bc <- phyloseq::distance(phy_genus, method = "bray")
ord <- ordinate(phy_genus, method = "PCoA", distance = dist_bc)

plot_ordination(phy_genus, ord, color = "group") + geom_point(size = 3)

#Permmanova
adonis2(as.matrix(dist_bc) ~ group, data = meta)

library(tibble)

meta <- meta %>%
  rownames_to_column("SampleID")

#Diffferential abundance(Wilcoxon+FDR)
da <- rel_df %>% 
  left_join(meta, by = "SampleID") %>%
  group_by(Genus) %>%
  summarise(p = wilcox.test(Percent ~ group)$p.value) %>%
  mutate(p_adj = p.adjust(p, method = "fdr")) %>%
  arrange(p_adj)

da

#LEFSe
lefse_df <- meta %>%
  left_join(otu %>% select(-SampleID), by = "SampleID")

write.table(lefse_df, "lefse_input.txt", sep = "\t", row.names = FALSE)

library(dplyr)

lefse_df <- meta %>%
  left_join(otu, by = "SampleID")

write.table(
  lefse_df,
  "lefse_input.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

head(otu[,1:5])
dim(otu)

meta2 <- meta %>%
  select(SampleID, time)

lefse_df <- meta2 %>%
  left_join(otu, by = "SampleID") %>%
  select(-SampleID)


head(lefse_df[,1:6])

write.table(
  lefse_df,
  file = "lefse_input.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)
