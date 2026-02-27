#==============================
      #Load the packages
#==============================
library(tidyverse)
library(impute)
library(FSA)

#==============================
        #Load the tables
#==============================

data <- read.csv('OLINK_Plasma_Cytokines_Immuno.csv',  h = T , sep = ';')
meta <- read.csv('Olink_metadata_Sample_ID_plasma.csv', h = T, sep = ',')

#=====================================================================
  #Filter the data table, remove NAs and proteins < than 5 columns
#=====================================================================
rownames(data) <- data$Cytokine
data <- data[,-1]

keep <- rowSums(is.na(data)) <= 5

datafiltered <- data[keep,]
table(is.na(datafiltered))

#===========================
       #Creating Plots
#===========================
meta <- meta[-c(21:28),]
meta$Group <- as.factor(meta$Group)
graphtable <- as.data.frame(datafiltered)
graphtable$Protein <- rownames(graphtable)
graphtable <- pivot_longer(graphtable, -Protein, 
                           names_to = "Sample", values_to = "NPX")
graphtable$Group <- substr(graphtable$Sample, 1, nchar(graphtable$Sample) - 1)

#==============================
             #PCA
#==============================
metapca <- as.data.frame(colnames(datafiltered))
metapca$Group <- substr(metapca$`colnames(datafiltered)`, 1, nchar(metapca$`colnames(datafiltered)`)-1)
table(metapca)
data_imputed <- impute.knn(as.matrix(datafiltered), k = 5)$data
data_imputed <- as.data.frame(data_imputed)


pca <- prcomp(t(data_imputed), 
              scale. = T, 
              center = T)
summary(pca)

pca_df <- as.data.frame(pca$x)
var_explained <- (pca$sdev^2 / sum(pca$sdev^2)) * 100
pca_df$Group <- metapca$Group
pcaplot <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
  geom_point(size = 3.5, stroke = 0.8) +
  stat_ellipse(level = 0.95, linewidth = 1.2, n = 200) +
  scale_color_manual(values = c('HC' = '#649CCC',
                                'CC' = '#F4A968',
                                'DC' = '#D41C1C'),
                     breaks = c('HC', 'CC', 'DC')) +
  labs(
    title = "PCA of Plasma Cytokine Profiles",
    x = paste0("PC1 (", round(var_explained[1], 1), "%)"),
    y = paste0("PC2 (", round(var_explained[2], 1), "%)")
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title = element_text(face = "bold"),
    axis.text = element_text(color = "black"),
    axis.line = element_line(linewidth = 0.8),
    legend.title = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 12),
    legend.key = element_blank()
  )
pcaplot
ggsave("PCA_Olink_Nature.pdf", pcaplot, width = 8, height = 8, dpi = 600, device = "pdf")

#=====================================
        #Statistical Analysis
#=====================================
group <- metapca$Group

kwtest1 <- apply(datafiltered, 1, function(x) {
  kruskal.test(x ~ group)$p.value
})

kw_results1 <- data.frame(
  Protein = rownames(datafiltered),
  p_value = kwtest1
)
#============================================
                  #(FDR)
#============================================
kw_results1$FDR <- p.adjust(kw_results1$p_value, method = "BH")

kw_results1 <- kw_results1[order(kw_results1$FDR), ]

write.table(kw_results1, 'Kruskal_With_out.txt', sep = '\t')

#============================================
            #Post - Hoc (Dunn)
#============================================
dunntable1 <- kw_results1[which(kw_results1$FDR < 0.05),]
dunn_list1 <- list()

for (prot in dunntable1$Protein) {
  
  values <- as.numeric(datafiltered[prot, ])
  
  df <- data.frame(
    value = values,
    group = group
  )
  
  df <- na.omit(df)
  
  if (length(unique(df$group)) > 1) {
    
    dunn_res <- dunnTest(value ~ group, data = df, method = "bh")
    
    dunn_list1[[prot]] <- cbind(
      Protein = prot,
      dunn_res$res
    )
  }
}
dunn_results1 <- do.call(rbind, dunn_list1)
write.csv(dunn_results1, "Dunn_results.csv", row.names = FALSE)