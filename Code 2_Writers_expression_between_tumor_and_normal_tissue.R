

##Compare expression of writers between tumor and normal tissue with raw p

setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC/writerexpression/")

library(tidyr)
library(ggpubr)
library(ggplot2)
library(tidyverse)


# tpm<- read.table("tpms_log2.txt",
#                    sep = "\t",
#                    header =F,
#                    row.names = 1
#                     )
# 
# tpm <- as.data.frame(t(tpm))
# rownames(tpm) <- NULL
# tpm <- tpm %>% column_to_rownames("V1") 
# 
# 
# writer <- read.table("44 writers.csv",
#                    sep = ",",
#                    header =T,
#                    row.names = NULL
#                     )
# 
# tpm_wx <-tpm[,writer[,1]] 
# 
# tpm_wx$group=substr(rownames(tpm_wx),14,16)
# 
# tpm_wx$group=ifelse(tpm_wx$group=="01A","Tumor","Normal")
# table(tpm_wx$group)

# write.table(tpm_wx,
#             file ="tpm_wx.txt",
#             sep = "\t",
#             row.names = T,
#             col.names = T
#             )
tpm_wx<- read.table("tpm_wx.txt",
                    sep = "\t",
                    header =T,
                    row.names = 1
)

df_long <- pivot_longer(tpm_wx, cols =colnames(tpm_wx)[1:44], names_to = "gene", values_to = "expression")

class(df_long$expression)
df_long$expression <- as.numeric(df_long$expression)


p <- ggplot(df_long, aes(x = gene, y = expression, fill = group)) +
  # Draw boxplots
  geom_boxplot(outlier.size = 0.5, 
               width = 0.6, 
               position = position_dodge(0.8)
  ) +
  # Manually set fill colors
  scale_fill_manual(values = c("#4DBBD5FF", "#E64B35FF")) +
  # Add statistical significance comparisons between groups
  stat_compare_means(aes(group = group), 
                     label = "p.signif", 
                     method = "wilcox.test"
  ) + 
  # Set axis labels
  labs(x = "", y = "Relative Expression") +
  
  theme(text = element_text(size = 15),
        axis.line = element_line(color = "black"),#xSet the color of the x- and y-axes
        axis.text.x = element_text(angle = 45, hjust = 1,size=14),
        axis.text.y = element_text(size = 14),
        axis.title.y = element_text(size = 14),
        panel.background = element_rect(fill = "white"),
        legend.position = "none",
  )
p	


# Configure the theme
theme(panel.background=element_rect(fill='transparent'),   ## Remove the background shading
      panel.grid=element_blank(),                          ## Remove grid lines
      # panel.border=element_blank(),                        ## Remove the plot border
      panel.border=element_rect(fill='transparent',        ## Set the plot border
                                color='transparent'),
      axis.line=element_line(colour="black",size=0.9),     ## Configure axis lines
      axis.title=element_text(#face="bold",
        size = 13),      ## Set the axis title font
      axis.title.x=element_blank(),                        ## Remove the x-axis title  
      axis.text.x = element_text(angle = 45, hjust = 1),# Adjust the x-axis label style
      axis.text=element_text(#face = "bold",
        size = 10),     ## Set the axis tick label font
      axis.ticks=element_line(color='black'),              ## Configure axis tick marks
      legend.position=c(0.15, 0.9),                        ## Set the legend position
      legend.direction = "horizontal",                      ## Set the arrangement of legend labels
      legend.title=element_text(#face = "bold",
        size=12),    ## Set the legend title font
      # legend.title=element_blank(),                        ## Remove the legend title         
      legend.text=element_text(#face = "bold",
        size=12),     ## Set the legend text font
      legend.background=element_rect(linetype="solid",     ## Set the legend background and border color
                                     colour ="black"))



ggsave(filename = "writer44.pdf", plot=p, width = 15, height = 5)

## Version with larger, bold text
library(ggplot2)
library(ggpubr)

p <- ggplot(
  df_long,
  aes(x = gene, y = expression, fill = group)
) +
  
  # 1. Draw boxplots
  geom_boxplot(
    outlier.size = 0.5,
    width = 0.6,
    position = position_dodge(0.8)
  ) +
  
  # 2. Set boxplot colors
  scale_fill_manual(
    values = c(
      "Normal" = "#4DBBD5FF",
      "Tumor" = "#E64B35FF"
    )
  ) +
  
  # 3. Add significance asterisks
  stat_compare_means(
    aes(group = group),
    label = "p.signif",
    method = "wilcox.test"
  ) +
  
  # 4. Set axis titles
  labs(
    x = "",
    y = "Relative Expression",
    fill = "group"
  ) +
  
  # 5. Preserve the original plot style
  theme(
    text = element_text(size = 15),
    
    # Axis lines
    axis.line = element_line(
      color = "black",
      linewidth = 0.9
    ),
    
    # Key modification: enlarge and bold the gene names on the x-axis
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 16,
      face = "bold",
      color = "black"
    ),
    
    # YY-axis tick labels
    axis.text.y = element_text(
      size = 14,
      color = "black"
    ),
    
    # YY-axis title
    axis.title.y = element_text(
      size = 16,
      color = "black"
    ),
    
    # XX-axis title
    axis.title.x = element_blank(),
    
    # White background
    panel.background = element_rect(
      fill = "white",
      color = NA
    ),
    
    # Remove grid lines
    panel.grid = element_blank(),
    
    # Remove the panel border
    panel.border = element_blank(),
    
    # Axis tick marks
    axis.ticks = element_line(
      color = "black"
    ),
    
    # Position the legend in the upper-left corner, consistent with the first figure
    legend.position = c(0.15, 0.90),
    legend.direction = "horizontal",
    
    legend.title = element_text(
      size = 12
    ),
    
    legend.text = element_text(
      size = 12
    ),
    
    legend.background = element_rect(
      fill = "white",
      color = "black",
      linewidth = 0.8
    )
  )

# Display the plot
print(p)

# Save as PDF
ggsave(
  filename = "writer44_bold.pdf",
  plot = p,
  width = 15,
  height = 5,
  units = "in"
)
