getwd()
library(ggplot2)
library(tidyverse)
  # set directory
  setwd("C:/Users/kiree/Documents/R/R2026")
        df <- read.csv("9V1_Astolides_10_AmB_5_7_since2021_sept2026_.csv")
    svg(filename = "C:\\Users\\kiree\\Documents\\R\\R_svg\\out.svg", width = 6, height = 4)
    
  # delete all rows with control (conc = 0)
  df1 <- df[c(df$concentration > 0), ]
  
  df2 <- df1[c(df1$date_exp != '27.02.2026'), ]
  df3 <- df2[c(df2$od_prot == 0.2), ]
  df4 <- df3[c(df3$concentration != 5), ]
  df5 <- df4[c(df4$date_exp != '15.10.2021'), ]

  

 ggplot(df4, aes(x = cells_added, y = CFU_perc, col  = cells_added, ymax = 100)) + geom_boxplot()+ geom_point() + facet_grid(cols = vars(concentration, drug))#+ facet_grid(cols = vars(concentration, grow_coditions_prot))
 
 
 dev.off()

