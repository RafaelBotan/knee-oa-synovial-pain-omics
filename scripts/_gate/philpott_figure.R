suppressWarnings(try(compiler::enableJIT(0), silent=TRUE))
suppressPackageStartupMessages(library(ggplot2))
OUT <- "./scripts/_gate"
df <- readRDS(file.path(OUT,"philpott_validation_results.rds"))$df
df$comp <- factor(df$comp, levels=c("lining","sub_int","vessel"),
                  labels=c("Lining","Sublining","Vessel"))
df$pain <- factor(df$pain, levels=c("less","more"), labels=c("Less pain","More pain"))
p <- ggplot(df, aes(comp, score, fill=pain)) +
  geom_boxplot(outlier.shape=NA, alpha=.7, position=position_dodge(.8)) +
  geom_point(aes(color=pain), position=position_jitterdodge(jitter.width=.12,dodge.width=.8),
             size=1.4, alpha=.65, show.legend=FALSE) +
  scale_fill_manual(values=c("Less pain"="#4393C3","More pain"="#B2182B")) +
  scale_color_manual(values=c("Less pain"="#2166AC","More pain"="#7A0E1E")) +
  labs(title="GSE99662 pain-UP program in independent Philpott cohort (GSE248454)",
       subtitle="GeoMx WTA; 16 more-pain vs 16 less-pain patients; one ROI/patient/compartment",
       x=NULL, y="pain-UP module score (mean z)", fill=NULL) +
  theme_classic(base_size=12) + theme(plot.title=element_text(face="bold",size=10.5))
ggsave(file.path(OUT,"philpott_module_score.png"), p, width=7.5, height=5, dpi=200)
cat("Figure saved.\n")
