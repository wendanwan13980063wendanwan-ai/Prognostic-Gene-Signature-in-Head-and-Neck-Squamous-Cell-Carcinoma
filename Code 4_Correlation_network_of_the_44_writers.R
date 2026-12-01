

##Construction of a Spearman correlation network among 44 RNA modification writer genes based on significant positive correlations (r ≥ 0.5, P ≤ 0.05).
#Spearman r ≥ 0.5
#Raw p < 0.05

getwd()
setwd(dir = "/Users/wendw/Desktop/HNSCC/HNSC_4/Correlation/")

library(tidyverse)
library(ggraph)
library(Hmisc)
library(igraph)
library(edgebundleR)
library(dplyr)

# data<- read.table("HNSC_tpms01A_survival.txt",
#                    sep = "\t",
#                    header =T,
#                    row.names = 1
#                     )
# 

# df=as.matrix(data[,writer[,1]])
# 
# write.table(df,
#             file ="df.txt",
#             sep = "\t",
#             row.names = T,
#             col.names = T
#             )
df<- read.table("df.txt",
                   sep = "\t",
                   header =T,
                   row.names = 1
                    )
writer <- read.table("44 writers.csv",
                   sep = ",",
                   header =T,
                   row.names = NULL
                    )

colnames(writer )[1]="from"
#Calculate correlations
df_cor <- rcorr(as.matrix(df),type = 'spearman')
df_cor_r <- df_cor$r
df_cor_p <- df_cor$P

df_cor_r[df_cor_p>0.05 |df_cor_r<0.5] = 0


#Convert the adjacency matrix to an edge list
edge_list <- df_cor_r %>%
  as_tibble(rownames = "from") %>%
  pivot_longer(cols = -from, names_to = "to", values_to = "weight") %>%
  filter(weight != 0, from != to) # Filter out zero-weight edges and self-loops

#Create the graph
df_igraph <- graph_from_data_frame(edge_list, directed =F)

# V(df_igraph)#Vertex attributes
# E(df_igraph)#Edge attributes
# attributes(V(df_igraph))# Inspect vertex attributes
# attributes(E(df_igraph))# Inspect edge attributes

#Set node colors
node <- edge_list %>%
  group_by(from) %>%
  summarise(mean_value = mean(weight, na.rm = TRUE)) %>% 
  as.data.frame
node<- node %>%
  left_join(writer, by = "from")
rownames(node)=node[,1] 
sorted_indices <- match(writer[,1],node[,1])  # Obtain matching indices
node<- node[sorted_indices, ] 
node<- node[complete.cases(node), ]
V(df_igraph)$Type <- node[,3]
# V(df_igraph)$Correction <- node[,2]


ggraph(df_igraph, layout = "circle") +
  # Configure edges
  geom_edge_arc(edge_width =0.2,
                color = "#90b4d2",
                # show.legend=T,
                show.legend = F,
                strength= 0.1) +
  # Set node size and color
  geom_node_point(aes(color=Type,
                      fill=Type),
                  size =4,
                  shape = 21,
                  show.legend = T
                  ) +
  # Set node labels
  geom_node_text(aes(label = name),
                 size = 1.8,
                 vjust = 0.5,
                 hjust = 0.5,
                 nudge_y = 0,   # Vertical adjustment
                 nudge_x = 0,   # Horizontal adjustment
                 repel = F,
                 check_overlap = F,
                 color = "black") +
  
  # Expand the plotting area
  expand_limits(x = c(-1.2, 1.2), y = c(-1.2, 1.2)) +
  coord_fixed()+#Fix the x-to-y axis aspect ratio
  theme_void()
