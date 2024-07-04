library(ggplot2)

df = read.table("common_freq-03-07-2024.tsv",sep='\t',header=T, stringsAsFactors = T)
df$score = ordered(df$score,levels=c("0", "1","2","3","4","5","6","7","8","9","10+"))
df$score = factor(df$score)

custom_order <- c("IMGT_only", "IMGT_KIHDB","KIHDB_only")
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

df = read.table("common_freq-all-03-07-2024.tsv",sep='\t',header=T, stringsAsFactors = T)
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
ggsave("Figure-Vs-IMGT_KIHDB_OGRDB.pdf", p)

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

