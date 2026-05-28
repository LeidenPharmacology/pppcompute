library(dplyr)
library(rxode2)
library(readr)
library(RecordLinkage)
library(stringr)
library(shiny)
# Specify the folder path
folder_path <- "C:\\pkpd-modeling\\pppcompute\\R\\Model"  # Replace with your actual folder path

# List all files in the folder
file_list <- list.files(path = folder_path, pattern = "\\.R$", full.names = TRUE)
anotherFile <- list.files(path = folder_path, pattern = "\\.R$", full.names = F)
modelDF <- c()
for(i in 1:length(file_list)){
  source(file_list[i])
  mod_meta$drug <- toupper(mod_meta$drug)
  mod_meta$chembl_id <- df.drug[df.drug$Name==mod_meta$drug,]$chembl_id
  mod_meta$file_name <- gsub("mod_|\\.R", "", anotherFile[i])
  
  tempRow <- c()
  tempRow$drug <- mod_meta$drug
  tempRow$is.prodrug <- ifelse(is.null(mod_meta$is.prodrug), yes = FALSE, no = TRUE)
  tempRow$n.cmt <-  length(mod$state)
  tempRow$is.covariate <- ifelse(length(mod_settings$covariate$name)>0, yes = TRUE, no = FALSE)
  tempRow$population <- mod_meta$population
  tempRow$route <- mod_meta$route
  tempRow$author <- mod_meta$author
  tempRow$year <- mod_meta$year
  tempRow$DOI <- mod_meta$DOI
  tempRow$journal <- mod_meta$journal
  tempRow$description <- mod_meta$description
  tempRow$chembl_id <- ifelse(isTruthy(mod_meta$chembl_id),yes = mod_meta$chembl_id, no = NA)
  tempRow$file_name <- gsub("mod_|\\.R", "", anotherFile[i])
  modelDF <- rbind(modelDF, as_tibble(tempRow))
  
}


# ##############################################
# Combined with the PPP-db of the model
mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP-COMPUTE-demo\\Data\\PPP_db.sqlite")
dbWriteTable(conn = mydb, name = "Drug_Model_Library", value = modelDF, overwrite = TRUE)
dbDisconnect(mydb)


