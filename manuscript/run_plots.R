library(ggplot2)

df = read.table("common_freq-07-Feb-2025.tsv",sep='\t',header=T, stringsAsFactors = T)
df$score = ordered(df$score,levels=c("0", "1","2","3","4","5","6","7","8","9","10+"))
df$score = factor(df$score)

custom_order <- c("IMGT_only","IMGT_KIHDB","KIHDB_only")
df$database <- ordered(df$database, levels = custom_order)

p = ggplot(df,aes(x=database, y=frequency, fill=score)) + geom_col(color = NA) + theme_bw() + scale_fill_brewer(palette = "RdBu", direction = -1)+theme(
  axis.text.x = element_text(size = 17),
  axis.text.y = element_text(size = 17),
  axis.title.x = element_text(size = 20),
  axis.title.y = element_text(size = 20),
  legend.title = element_text(size = 18),
  legend.text = element_text(size = 16)
) + xlab("Database") + ylab("Contribution of uncommon SNPs") + guides(fill = guide_legend(title = "SNPs count"))
ggsave("Figure-Vs-IMGT_KIHDB.pdf", p)

df = read.table("common_freq-DJ-03-07-2024.tsv",sep='\t',header=T, stringsAsFactors = T)
df$score = ordered(df$score,levels=c("0", "1","2","3","4","5","6","7","8","9","10+"))
df$score = factor(df$score)

custom_order <- c("IMGT_only", "IMGT_KIHDB", "KIHDB_only")
df$database <- ordered(df$database, levels = custom_order)

p = ggplot(df,aes(x=database, y=frequency, fill=score)) + geom_col(color = NA) + theme_bw() + scale_fill_brewer(palette = "RdBu", direction = -1)+theme(
  axis.text.x = element_text(size = 17),
  axis.text.y = element_text(size = 17),
  axis.title.x = element_text(size = 20),
  axis.title.y = element_text(size = 20),
  legend.title = element_text(size = 18),
  legend.text = element_text(size = 16)
) + xlab("Database") + ylab("Contribution of uncommon SNPs") + guides(fill = guide_legend(title = "SNPs count"))
ggsave("Figure-DJs-IMGT_KIHDB.pdf", p)

# Frequency plot
df = read.table("common_freq-all-07-Feb-2025.tsv",sep='\t',header=T, stringsAsFactors = T)
df$score = ordered(df$score,levels=c("0", "1","2","3","4","5","6","7","8","9","10+"))
df$score = factor(df$score)

custom_order <- c("IMGT", "AIRR-C","KIAVRA")
df$database <- ordered(df$database, levels = custom_order)

p = ggplot(df,aes(x=database, y=frequency, fill=score)) + geom_col(color = NA) + theme_bw() + scale_fill_brewer(palette = "RdBu", direction = -1)+
  theme(
    axis.text.x = element_text(size=19),
    axis.text.y = element_text(size=19),
    axis.title.x = element_text(size=21),
    axis.title.y = element_text(size=21),
    legend.title = element_text(size=24),
    legend.text = element_text(size=22),
    legend.key.size = unit(1, 'cm')
  ) +  xlab("Database") + ylab("Contribution of uncommon SNPs") + guides(fill = guide_legend(title = "SNPs"))
#ggsave("Figure-Vs-IMGT_KIAVRA_OGRDB.svg", p)

ggsave("Figure-Vs-IMGT_KIAVRA_OGRDB.svg",
       plot = p,
       width = 8,      # Width in inches
       height = 6,      # Height in inches
       dpi = 300)       # Resolution in dots per inch
ggsave("Figure-Vs-IMGT_KIAVRA_OGRDB.pdf",
       plot = p,
       width = 8,      # Width in inches
       height = 6,      # Height in inches
       dpi = 300)       # Resolution in dots per inch\


# Counts plot
# Read the data
df = read.table("common_freq-all-07-Feb-2025.tsv", sep='\t', header=TRUE, stringsAsFactors=TRUE)

# Set up the score factor levels in the correct order
df$score = ordered(df$score, levels=c("0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10+"))
df$score = factor(df$score)

# Set up custom order for databases
custom_order <- c("IMGT", "AIRR-C", "KIAVRA")
df$database <- ordered(df$database, levels=custom_order)

# Create the plot using count instead of frequency
p = ggplot(df, aes(x=database, y=count, fill=score)) +  # Changed from frequency to count
  geom_col(color=NA) +
  theme_bw() +
  scale_fill_brewer(palette="RdBu", direction=-1) +
  theme(
    axis.text.x = element_text(size=19),
    axis.text.y = element_text(size=19),
    axis.title.x = element_text(size=21),
    axis.title.y = element_text(size=21),
    legend.title = element_text(size=24),
    legend.text = element_text(size=22),
    legend.key.size = unit(1, 'cm')
  ) +
  xlab("Database") +
  ylab("Count of uncommon SNPs") +  # Changed y-axis label to reflect counts
  guides(fill=guide_legend(title="SNPs"))

# Save as SVG
ggsave("Figure-Vs-IMGT_KIAVRA_OGRDB-counts.svg",
       plot=p,
       width=8,      # Width in inches
       height=6,      # Height in inches
       dpi=300)       # Resolution in dots per inch

# Save as PDF
ggsave("Figure-Vs-IMGT_KIAVRA_OGRDB-counts.pdf",
       plot=p,
       width=8,      # Width in inches
       height=6,      # Height in inches
       dpi=300)       # Resolution in dots per inch



df = read.table("common_freq-DJ-all-03-07-2024.tsv",sep='\t',header=T, stringsAsFactors = T)
df$score = ordered(df$score,levels=c("0", "1","2","3","4","5","6","7","8","9","10+"))
df$score = factor(df$score)

custom_order <- c("IMGT", "AIRR-C","KIHDB")
df$database <- ordered(df$database, levels = custom_order)

p = ggplot(df,aes(x=database, y=frequency, fill=score)) + geom_col(color = NA) + theme_bw() + scale_fill_brewer(palette = "RdBu", direction = -1)+theme(
  axis.text.x = element_text(size = 17),
  axis.text.y = element_text(size = 17),
  axis.title.x = element_text(size = 20),
  axis.title.y = element_text(size = 20),
  legend.title = element_text(size = 18),
  legend.text = element_text(size = 16)
) + xlab("Database") + ylab("Contribution of uncommon SNPs") + guides(fill = guide_legend(title = "SNPs count"))
ggsave("Figure-DJs-IMGT_KIHDB_OGRDB.pdf", p)

