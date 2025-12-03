#--------------------------------------------------------------------------------
# TRANSLATE THE NAMES OF THE SEDIMENTS FROM FINNISH TO ENGLISH
# CALCULATE THE TOTAL AMOUNT OF EACH TYPE OF SEDIMENT AND THEIR PERCENTAGES
# CREATE A SUMMARY TABLE FOR EACH TYPE OF SEDIMENT
#-------------------------------------------------------------------------------------------
# AUTHOR: TIM CASANDA GIBSON
# DATE DECEMBER 3, 2025
#-------------------------------------------------------------------------------------------
# CLEAR MEMORY
rm(list=ls())

# INSTALL PACKAGES
#install.packages("dplyr")
#install.packages("ggplot2")
install.packages("tidyverse")
# LOAD THE LIBRARIES
library(dplyr)
library(ggplot2)
library(tidyverse)
#-------------------------------------------------------------------------------------------
# LOAD LIBRARIES
data <- read.csv("final_1.csv")
head(data)
colnames(data)
#-------------------------------------------------------------------------------------------
# Display the name of the attributes in the surface_sediment column
unique(data$surface_sediment)
# The deposits in the surface sediments are:
# hieno Hieta (HHt) RT, Rahkaturve (St) RT, Sora (Sr) RT, Hiekka (Hk) RT, Lieju (Lj) RT,
# Hienoainesmoreeni (HMr) RT, Saraturve (Ct) RT, Hiekkamoreeni (Mr) RT, Savi (Sa) RT
# A TOTAL OF 9 DIFFERENT SURFACE SEDIMENTS
# COUNT THE SEDIMENTS TO CONFIRM
table(data$surface_sediment)
#-------------------------------------------------------------------------------------------
# RECODE THE SURFACE SEDIMENT NAMES FROM FINNISH TO ENGLISH
data <- data %>%
  mutate(surface_sediment = recode(surface_sediment,
                                   "hieno Hieta (HHt) RT"       = "Fine Sand",
                                   "Rahkaturve (St) RT"         = "Sphagnum Peat",
                                   "Sora (Sr) RT"               = "Gravel",
                                   "Hiekka (Hk) RT"             = "Sand",
                                   "Lieju (Lj) RT"              = "Gyttja",
                                   "Hienoainesmoreeni (HMr) RT" = "Fine-grained Till",
                                   "Saraturve (Ct) RT"          = "Carex Peat",
                                   "Hiekkamoreeni (Mr) RT"      = "Sandy Till",
                                   "Savi (Sa) RT"               = "Clay"
  ))
#-------------------------------------------------------------------------------------------
# TRANSLATE THE NAMES OF THE SEDIMENTS FROM FINNISH TO ENGLISH
#data$surface_sediment <- gsub("hieno Hieta (HHt) RT", "Fine Sand", data$surface_sediment, fixed = TRUE)
#data$surface_sediment <- gsub("Rahkaturve (St) RT", "Sphagnum Peat", data$surface_sediment, fixed = TRUE)
#data$surface_sediment <- gsub("Sora (Sr) RT", "Gravel", data$surface_sediment, fixed = TRUE)
#data$surface_sediment <- gsub("Hiekka (Hk) RT", "Sand", data$surface_sediment, fixed = TRUE)
#data$surface_sediment <- gsub("Lieju (Lj) RT", "Gyttja", data$surface_sediment, fixed = TRUE)
#data$surface_sediment <- gsub("Hienoainesmoreeni (HMr) RT", "Fine-grained Till", data$surface_sediment, fixed = TRUE)
#data$surface_sediment <- gsub("Saraturve (Ct) RT", "Carex Peat", data$surface_sediment, fixed = TRUE)
#data$surface_sediment <- gsub("Hiekkamoreeni (Mr) RT", "Sandy Till", data$surface_sediment, fixed = TRUE)
#data$surface_sediment <- gsub("Savi (Sa) RT", "Clay", data$surface_sediment, fixed = TRUE)
#-------------------------------------------------------------------------------------------
# VERIFY THE TRANSLATION
unique(data$surface_sediment)
#-------------------------------------------------------------------------------------------
# FIRST CHECK THE NAMES OF THE base_sediment COLUMN
unique(data$base_sediment)

# The deposits in the base sediments are:
# Hiekka (Hk) RT, Savi (Sa) RT, Saraturve (Ct) RT, hieno Hieta (HHt) RT, Hienoainesmoreeni (HMr) RT, Sora (Sr) RT, Rahkaturve (St) RT, Lieju (Lj) RT, Hiekkamoreeni (Mr) RT
# A TOTAL OF 9 DIFFERENT BASE SEDIMENTS

# COUNT THE SEDIMENTS TO CONFIRM
table(data$base_sediment)
length(unique(data$base_sediment))

# RECODE THE BASE SEDIMENT NAMES FROM FINNISH TO ENGLISH
data <- data %>%
  mutate(base_sediment = recode(base_sediment,
                                "Hiekka (Hk) RT"             = "Sand",
                                "Savi (Sa) RT"               = "Clay",
                                "Saraturve (Ct) RT"          = "Carex Peat",
                                "hieno Hieta (HHt) RT"       = "Fine Sand",
                                "Hienoainesmoreeni (HMr) RT" = "Fine-grained Till",
                                "Sora (Sr) RT"               = "Gravel",
                                "Rahkaturve (St) RT"         = "Sphagnum Peat",
                                "Lieju (Lj) RT"              = "Gyttja",
                                "Hiekkamoreeni (Mr) RT"      = "Sandy Till"
  ))
#-------------------------------------------------------------------------------------------
# VERIFY THE TRANSLATION
unique(data$base_sediment)
#-------------------------------------------------------------------------------------------
# CHECK THE NAME OF THE superficial_deposits COLUMN
unique(data$superficial_deposits)
# The deposits in the superficial deposits are:
# Jäätikköjokimuodostuma (harju, delta), hiekkavaltainen (HkM) 
#   Jäätikköjokimuodostuma (harju, delta), soravaltainen (SrM) 
# 
# A TOTAL OF 5 DIFFERENT SUPERFICIAL DEPOSITS
table(data$superficial_deposits)
length(unique(data$superficial_deposits))
#-------------------------------------------------------------------------------------------
# RECODE THE SUPERFICIAL DEPOSITS NAMES FROM FINNISH TO ENGLISH
data <- data %>% mutate(superficial_deposits = recode(superficial_deposits,
                                                      "Jäätikköjokimuodostuma (harju, delta), hiekkavaltainen (HkM)" = "Glacial River Formation (esker, delta), sandy formation",
                                                      "Jäätikköjokimuodostuma (harju, delta), soravaltainen (SrM)" =   "Glacial River Formation (esker, delta), gravelly formation",
                                                      "Moreenikumpuja, pääaines hiekkamoreenia (KMrM)"  = "Moraine Hill, main component Sandy Till",
                                                      "Reunamuodostuma, pääaines hiekkamoreenia (RMrM)" = "Marginal Formation, main component Sandy Till"
))
#-------------------------------------------------------------------------------------------
# CONFIRM THE TRANSLATION
unique(data$superficial_deposits)
table(data$superficial_deposits)
#-------------------------------------------------------------------------------------------
# SAVE A COPY OF THE TRANSLATED DATASET AS A CSV FILE
new_data <- data
write.csv(new_data, "translated_data", row.names = FALSE)
#-------------------------------------------------------------------------------------------

# CREATE A NEW DATASET WITH ONLY columns Point_type, dist2flightLine, surface_sediment, base_sediment, superficial_deposits
deposits <- new_data %>%
  select(Point_type, dist2flightLine, surface_sediment, base_sediment, superficial_deposits)
head(deposits)

# COUNT THE TOTAL AMOUNT OF DEPSITS FOR EACH TYPE OF SURFACE SEDIMENT
surface_sediment_counts <- deposits %>%
  group_by(surface_sediment) %>%
  summarise(count = n())
print(surface_sediment_counts)

# COUNT THE TOTAL AMOUNT OF DEPSITS FOR EACH TYPE OF BASE SEDIMENT
base_sediment_counts <- deposits %>%
  group_by(base_sediment) %>%
  summarise(count = n())
print(base_sediment_counts)

# COUNT THE TOTAL AMOUNT OF DEPSITS FOR EACH TYPE OF SUPERFICIAL DEPOSIT
superficial_deposits_counts <- deposits %>%
  group_by(Point_type, superficial_deposits) %>%
  summarise(count = n())
print(superficial_deposits_counts)

#-------------------------------------------------------------------------------------------

# COUNT THE TOTAL SURFACE SEDIMENTS
total_surface_sediments <- nrow(deposits)
print(total_surface_sediments)
#-------------------------------------------------------------------------------------------
# COUNT THE TOTAL BASE SEDIMENTS
total_base_sediments <- nrow(deposits)
print(total_base_sediments)
#-------------------------------------------------------------------------------------------
# COUNT THE TOTAL SUPERFICIAL DEPOSITS
total_superficial_deposits <- nrow(deposits)
print(total_superficial_deposits)
#-------------------------------------------------------------------------------------------

# GROUP THE SURFACE SEDIMENT SUMMARY BY THE COUNT OF EACH DEPOSIT TYPE AND CALCULATE THE PERCENTAGE OF THE GROUPED SURFACE SEDIMENT SUMMARY
surface_sediment_summary <- surface_sediment_counts %>%
  mutate(percentage = (count / total_surface_sediments) * 100)
print(surface_sediment_summary)
#-------------------------------------------------------------------------------------------
# GROUP THE BASE SEDIMENT SUMMARY BY THE COUNT OF EACH DEPOSIT TYPE AND CALCULATE THE PERCENTAGE OF THE GROUPED BASE SEDIMENT SUMMARY
base_sediment_summary <- base_sediment_counts %>%
  mutate(percentage = (count / total_base_sediments) * 100)
print(base_sediment_summary)
#-------------------------------------------------------------------------------------------
# GROUP THE SUPERFICIAL DEPOSITS SUMMARY BY THE COUNT OF EACH DEPOSIT TYPE AND CALCULATE THE PERCENTAGE OF THE GROUPED SUPERFICIAL DEPOSITS SUMMARY
superficial_deposits_summary <- superficial_deposits_counts %>%
  mutate(percentage = (count / total_superficial_deposits) * 100)
print(superficial_deposits_summary)
#-------------------------------------------------------------------------------------------

# ADD THE TOTAL COUNT OF POINT TYPE FOR EACH SURFACE SEDIMENT TO THE SURFACE SEDIMENT TABLE
surface_sediment_summary <- deposits %>%
  group_by(surface_sediment, Point_type) %>%
  summarise(count = n()) %>%
  pivot_wider(names_from = Point_type, values_from = count, values_fill = 0) %>%
  left_join(surface_sediment_summary, by = "surface_sediment")
print(surface_sediment_summary)

# ADD THE TOTAL COUNT OF POINT TYPE FOR EACH BASE SEDIMENT TO THE BASE SEDIMENT TABLE
base_sediment_summary <- deposits %>%
  group_by(base_sediment, Point_type) %>%
  summarise(count = n()) %>%
  pivot_wider(names_from = Point_type, values_from = count, values_fill = 0) %>%
  left_join(base_sediment_summary, by = "base_sediment")
print(base_sediment_summary)

# ADD THE TOTAL COUNT OF POINT TYPE FOR EACH SUPERFICIAL DEPOSIT TO THE SUPERFICIAL DEPOSITS TABLE
superficial_deposits_summary <- deposits %>%
  group_by(superficial_deposits, Point_type) %>%
  summarise(count = n()) %>%
  pivot_wider(names_from = Point_type, values_from = count, values_fill = 0) %>%
  left_join(superficial_deposits_summary, by = "superficial_deposits")
print(superficial_deposits_summary)

#-------------------------------------------------------------------------------------------
# SAVE THE FINAL SURFACE SEDIMENT SUMMARY TABLE AS A CSV FILE
write.csv(surface_sediment_summary, "surface_sediment_summary.csv", row.names = FALSE)

# SAVE THE FINAL BASE SEDIMENT SUMMARY TABLE AS A CSV FILE
write.csv(base_sediment_summary, "base_sediment_summary.csv", row.names = FALSE)

# SAVE THE FINAL SUPERFICIAL DEPOSITS SUMMARY TABLE AS A CSV FILE
write.csv(superficial_deposits_summary, "superficial_deposits_summary.csv", row.names = FALSE)
#-------------------------------------------------------------------------------------------
# END OF THE SCRIPT