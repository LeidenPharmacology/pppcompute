############## extract information from drugbank ######################
library(xml2)
library(dplyr)
library(purrr)
library(stringr)

# Read the XML file
pg <-read_xml("C:\\Database\\drugbank_all_full_database\\full database.xml")

# Get the namespaces
namespaces <- xml_ns(pg)

# Function to extract drug information
extract_drug_info <- function(drug_node) {
  list(
    drugbank_id = xml_text(xml_find_first(drug_node, ".//d1:drugbank-id[@primary='true']", namespaces)),
    name = xml_text(xml_find_first(drug_node, ".//d1:name", namespaces)),
    description = xml_text(xml_find_first(drug_node, ".//d1:description", namespaces)),
    groups = paste(xml_text(xml_find_all(drug_node, ".//d1:group", namespaces)), collapse = "; "),
    atc_codes = paste(xml_text(xml_find_all(drug_node, ".//d1:atc-code", namespaces)), collapse = "; "),
    categories = paste(xml_text(xml_find_all(drug_node, ".//d1:category", namespaces)), collapse = "; "),
    mechanism_of_action = xml_text(xml_find_first(drug_node, ".//d1:mechanism-of-action", namespaces)),
    pharmacodynamics = xml_text(xml_find_first(drug_node, ".//d1:pharmacodynamics", namespaces)),
    absorption = xml_text(xml_find_first(drug_node, ".//d1:absorption", namespaces)),
    half_life = xml_text(xml_find_first(drug_node, ".//d1:half-life", namespaces)),
    route_of_elimination = xml_text(xml_find_first(drug_node, ".//d1:route-of-elimination", namespaces)),
    volume_of_distribution = xml_text(xml_find_first(drug_node, ".//d1:volume-of-distribution", namespaces)),
    clearance = xml_text(xml_find_first(drug_node, ".//d1:clearance", namespaces)),
    protein_binding = xml_text(xml_find_first(drug_node, ".//d1:protein-binding", namespaces)),
    cas_id = xml_text(xml_find_first(drug_node, ".//d1:cas-number", namespaces)),
    chembl_id = xml_text(xml_find_first(drug_node, ".//d1:external-identifier[d1:resource='ChEMBL']//d1:identifier", namespaces))
  )
}

# Find all drug nodes
drug_nodes <- xml_find_all(pg, "//d1:drug", namespaces)


# Process drug nodes in chunks
chunk_size <- 1000
drug_chunks <- split(drug_nodes, ceiling(seq_along(drug_nodes) / chunk_size))

results <- map(drug_chunks, function(chunk) {
  map_dfr(chunk, extract_drug_info)
})

# Combine results
drugs_df <- bind_rows(results)

# # Print the first few rows
# print(head(drugs_df))
drugs_df <- drugs_df[!is.na(drugs_df$drugbank_id),]
# Save the results to a CSV file
write.csv(drugs_df, "C:\\Database\\drugbank_all_full_database\\drugbank_data.csv", row.names = FALSE)
drugs_df <- read.csv("C:\\Database\\drugbank_all_full_database\\drugbank_data.csv")

clearanceDF <- c()
for (i in 1:nrow(drugs_df)){
  tempRow <- c()
  tempRow$Drugbank_id <- drugs_df$drugbank_id[i]
  tempRow$Name <- toupper(drugs_df$name[i])
  tempRow$Chembl_id <- drugs_df$chembl_id[i]
  tempDes <- gsub("\\s*\\([^\\)]+\\)", "", drugs_df$clearance[i]) #get rid of all content in quotes
  tempDes <- gsub("\n", " ", tempDes) #get rid of the return symbol
  tempDes <- gsub(",", " ", tempDes) #get rid of the coma
  tempDes <- gsub("['[']", " ", tempDes) #get rid of the bracket square
  tempDes <- str_split(tempDes, "was|[*]|is|between|approximately|averaging|averaged|of|about|[,]|and|than|[:]|were") #separate with the keywords
  clearanceRow <- lapply(tempDes[[1]], function(x){
    if(x=="" || x==" " ){
      return(data.frame(v1 = double(), v2 = character()))
    }
    resultRow <- read.table(text = x, fill = TRUE,  as.is = TRUE)

    if(ncol(resultRow)>=2){
      print(resultRow)
      if((any(utf8ToInt(as.character(resultRow$V2))==8211) || any(utf8ToInt(as.character(resultRow$V2))==45) || # here is the dash '-'
          any(utf8ToInt(as.character(resultRow$V2))==177) ||any(grepl("and", resultRow$V2))) && # here is the "±"
         (is.numeric(resultRow$V1)) && (is.numeric(resultRow$V3))){
        # if the form is "2-3 mL/min", then it will "return 2.5 ml/min"
        if(!any(utf8ToInt(as.character(resultRow$V2))==177) &&# here is the "±"
           !any(utf8ToInt(as.character(resultRow$V2))==43)){# here is the "+"
          resultRow$V1 <- (resultRow$V1 + resultRow$V3) / 2
        }
        if(!is.null(resultRow$V4)){
          resultRow$V2 <- resultRow$V4
        }
      }else{
        if(any(!grepl("L/", resultRow$V2))){ #Here is the normal unit for clearance
          resultRow <- data.frame(V1 = double(), V2 = character())
        }
      }
      resultRow <- resultRow[,1:2]
    }else{
      resultRow <- data.frame(V1 = double(), V2 = character())
    }
    resultRow$V1 <- as.numeric(resultRow$V1)
    resultRow <- resultRow[!is.na(resultRow$V1),]
    return(resultRow)
  })
  clearanceRow <- do.call(rbind, clearanceRow)
  if(nrow(clearanceRow) == 0){
    clearanceRow[1,] <- c(-999, NA) #This is the current indication of the no value
  }
  tempRow$value <- as.numeric(clearanceRow$V1)
  tempRow$unit <- as.character(clearanceRow$V2)  
  tempRow <- as_tibble(tempRow )
  clearanceDF <- add_row(tempRow, clearanceDF)
}
clearanceDF.woNA <- clearanceDF[!is.na(clearanceDF$unit),]
# 783 drugs
tempCL <- clearanceDF.woNA %>% group_by(Drugbank_id) %>% group_split
for (i in 1:length(tempCL)){
  tempUnit <- tempCL[[i]]$unit
  tempUnit <- gsub("[.]","",tempUnit)
  if(length(unique(tempUnit))!=1){
    newUnit <- tempUnit[grepl("L/", tempUnit)][1]
    tempUnit <- rep(newUnit, length(tempUnit))
  }
  tempCL[[i]]$unit <- tempUnit
}
clearanceDF.woNA <- do.call(rbind, tempCL)

vddDF <- c()
for (i in 1:nrow(drugs_df)){
  tempRow <- c()
  tempRow$Drugbank_id <- drugs_df$drugbank_id[i]
  tempRow$Name <- toupper(drugs_df$name[i])
  tempRow$Chembl_id <- drugs_df$chembl_id[i]
  tempDes <- gsub("\n", " ", drugs_df$volume_of_distribution[i]) #get rid of the return symbol
  tempDes <- gsub("['[']", " ", tempDes) #get rid of the bracket square
  tempDes <- str_split(tempDes, "was|[*]|is|between|approximately|averaging|averaged|of|about|[,]|and|than|were") #separate with the keywords
  vddRow <- lapply(tempDes[[1]], function(x){
    if(x=="" || x==" " || x=="  "){ # check up to 2 spaces
      return(data.frame(v1 = double(), v2 = character()))
    }
    resultRow <- read.table(text = x, fill = TRUE,  as.is = TRUE)
    
    if(ncol(resultRow)>=2){
      print(resultRow)
      if((any(utf8ToInt(as.character(resultRow$V2))==8211) || any(utf8ToInt(as.character(resultRow$V2))==45) || 
          any(utf8ToInt(as.character(resultRow$V2))==177) ||any(grepl("and", resultRow$V2))) &&
         (is.numeric(resultRow$V1)) && (is.numeric(resultRow$V3))){
        # if the form is "2-3 mL/min", then it will "return 2.5 ml/min"
        if(!any(utf8ToInt(as.character(resultRow$V2))==177) &&
           !any(utf8ToInt(as.character(resultRow$V2))==43)){
          resultRow$V1 <- (resultRow$V1 + resultRow$V3) / 2
        }
        
        if(is.null(resultRow$V4)){
          resultRow$V2 <- "L"
        }else{
          resultRow$V2 <- resultRow$V4
        }

      }else{
        if(any(!grepl("L", resultRow$V2))){ #Here is the normal unit for clearance
          resultRow <- data.frame(V1 = double(), V2 = character())
        }
      }
      resultRow <- resultRow[,1:2]
    }else{
      resultRow <- data.frame(V1 = double(), V2 = character())
    }
    resultRow$V1 <- as.numeric(resultRow$V1)
    resultRow <- resultRow[!is.na(resultRow$V1),]
    return(resultRow)
  })
  vddRow <- do.call(rbind, vddRow)
  if(nrow(vddRow) == 0){
    vddRow[1,] <- c(-999, NA) #This is the current indication of the no value
  }
  tempRow$value <- as.numeric(vddRow$V1)
  tempRow$unit <- as.character(vddRow$V2)  
  tempRow <- as_tibble(tempRow )
  
  vddDF <- add_row(tempRow, vddDF)
}
# 781 drugs
vddDF.woNA <- vddDF[!is.na(vddDF$unit),]
tempCL <- vddDF.woNA %>% group_by(Drugbank_id) %>% group_split
for (i in 1:length(tempCL)){
  tempUnit <- tempCL[[i]]$unit
  tempUnit <- gsub("[.]","",tempUnit)
  if(length(unique(tempUnit))!=1){
    newUnit <- tempUnit[grepl("L", tempUnit)][1]
    tempUnit <- rep(newUnit, length(tempUnit))
  }
  tempCL[[i]]$unit <- tempUnit
}
vddDF.woNA <- do.call(rbind, tempCL)


newDF <- merge(clearanceDF, vddDF, by="Drugbank_id")
drugName <- newDF$Name.x %>% unique
newOrderDF <- c()
for(i in 1:length(drugName)){
  clRow <- clearanceDF[clearanceDF$Name == drugName[i],]
  vddRow <- vddDF[vddDF$Name == drugName[i],]
  tempRow <- c()
  if(nrow(clRow) == nrow(vddRow)){
    tempRow <- cbind(clRow, vddRow[,c('value','unit')])
    colnames(tempRow) <- c("Drugbank_id","Name","Chembl_id","clearance","cl_unit","vdd","vdd_unit")
  }else{
    tempRow <- merge(clRow, vddRow,by = 'Drugbank_id', all = FALSE)
    tempRow <- tempRow[,-c(6,7)]
    colnames(tempRow) <- c("Drugbank_id","Name","Chembl_id","clearance","cl_unit","vdd","vdd_unit")
  }
  newOrderDF <- rbind(newOrderDF, tempRow)
}

# middle save for later work
write.csv(clearanceDF.woNA, "C:\\Database\\drugbank_all_full_database\\drugbank_clearance.csv", row.names = FALSE)
write.csv(vddDF.woNA, "C:\\Database\\drugbank_all_full_database\\drugbank_vdd.csv", row.names = FALSE)

tempVDD <- vddDF.woNA %>% group_by(Drugbank_id) %>% group_split
tempCL <- clearanceDF.woNA %>% group_by(Drugbank_id) %>% group_split
clDrugBankID <- clearanceDF.woNA$Drugbank_id %>% unique
combineDF <- c()
c.id <- 1
for(i in 1:length(tempVDD)){
  tempID <- tempVDD[[i]]$Drugbank_id %>% unique
  if (tempID %in% clDrugBankID){
    pos <- which(clDrugBankID %in% tempID)
    tempDF <- tempVDD[[i]]
    colnames(tempDF)[4:5] <- c("volume_of_distribution","vd_unit")
    minRow <- nrow(tempDF)
    if(minRow > nrow(tempCL[[pos]])){
      minRow <- nrow(tempCL[[pos]])
    }
    tempDF <- cbind(tempDF[1:minRow,], tempCL[[pos]][1:minRow,4:5])
    combineDF[[c.id]] <- tempDF
    c.id <- c.id+1
  }
}

# 520 drugs and 617 PK entrys
drugbank.pk.final <- do.call(rbind, combineDF)
write.csv(drugbank.pk.final, "C:\\Database\\drugbank_all_full_database\\final_pk.csv", row.names = FALSE)
drugbank.pk.final <- read.csv("C:\\Database\\drugbank_all_full_database\\final_pk.csv")
# we cannot do this one and it only left 494 drugs
# here is where the part we need to fill in by using the lombardo et al 2018 dataset
library(readxl)
# 1352 drugs
df.eva <- readxl::read_excel("C:\\Database\\Lombardo2018\\Supplemental_82966_revised_corrected.xlsx", sheet = 1)
df.eva$Name <- toupper(df.eva$Name)
colnames(df.eva)[2] <- "cas_id"

df.eva.new <- merge(df.eva, drugs_df, by="cas_id")
write.csv(df.eva.new, "C:\\Database\\Lombardo2018\\full_dataset_drugbank.csv", row.names = FALSE)

tempDF <- df.eva.new[df.eva.new$drugbank_id %in% drugbank.pk.final$Drugbank_id,]
newDF <- c()
for(i in 1:nrow(tempDF)){
  if(!(is.na(tempDF[i,]$`human VDss (L/kg)`)||is.na(tempDF[i,]$`human CL (mL/min/kg)`))){
    tempRow <- data.frame(Drugbank_id = tempDF[i,]$drugbank_id,
                          Name = toupper(tempDF[i,]$Name),
                          Chembl_id = tempDF[i,]$chembl_id,
                          volume_of_distribution = tempDF[i,]$`human VDss (L/kg)`,
                          vd_unit = "L/kg",
                          value = tempDF[i,]$`human CL (mL/min/kg)`,
                          unit = "mL/min/kg")
    newDF[[i]] <- tempRow
  }

}
newDF <- do.call(rbind, newDF)

#combine lombardo with the drugbank
# new pk dataframe 520 drugs, 785 entries
a <- rbind(newDF, drugbank.pk.final)
a <- a %>% arrange(Drugbank_id)


library(DBI)
mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP-COMPUTE-demo\\Data\\PPP_db.sqlite")
dbWriteTable(conn = mydb, name = "Drug_PK_Property", value = a, overwrite = TRUE)
dbDisconnect(conn = mydb)


######################### gpt
library(gptr)
library(data.table)
library(tibble)
library(stringr)
library(readr)
library(jsonlite)
clean_text <- function(text) {
  # Remove <sub> tags
  text <- gsub("</sub>", "", text)
  text <- gsub("<sub>", "", text)
  text <- gsub("&rsquo;", "", text)
  # Remove backslashes
  text <- gsub("\\\\", "", text)
  
  # Remove bracketed alphanumeric codes
  text <- gsub("\\[\\w+\\]", "", text)
  
  # Remove extra whitespace
  text <- gsub("\\s+", " ", text)
  text <- trimws(text)
  
  return(text)
}

Sys.setenv(OPENAI_API_KEY = "YOUR-KEY")
tmaxDF <- c()
rawAbsoption <- vector(mode="list", nrow(drugs_df))
for (i in 16046:nrow(drugs_df)){
  tempRow <- c()
  if(!is.na(drugs_df$absorption[i])){
    # For Vd, "Can you extract information and create a table with 3 columns (Parameter, Value, and Unit) to include volume of distribution or Vd or distribution (labelled as Vd); and clearance or CL (labelled as CL) from"
    response <- get_response(user_input = paste0("Can you extract information and create a table with 3 columns (Parameter, Value, and Unit) to include Tmax;  absorption rate constant (labelled as Ka); and Bioavailability from", 
                                                 clean_text(drugs_df$absorption[i]), "in a table and without the natural language reply")
                             ,system_specification = "You are a pharmacologist"
                             # ,model = "gpt-4o-mini"
                             )
    if(!is.na(parse_number(response$choices$message$content))){
      tempRow$drugbank_id <- drugs_df$drugbank_id[i]
      tempRow$Name <- drugs_df$name[i] %>% toupper
      tempRow$chembl_id <- drugs_df$chembl_id[i]
      tempRow$Ka <- NA
      tempRow$Ka_unit <- NA
      tempRow$Tmax <- NA
      tempRow$Tmax_unit <- NA
      # tempRow$Administration <- NA
      # tempRow$Dose <- NA
      # tempRow$Dose_unit <- NA
      tempRow$'Bioavailability (%)' <- NA
    }else{
      text <- str_extract(response$choices$message$content, "\\|.*?\\|.*?\\|.*?\\|(\\n\\|.*?\\|.*?\\|.*?\\|)*")
      df <- read.table(text = text, header = TRUE, sep = "|", stringsAsFactors = FALSE)
      #start to get rid of the first column and row
      df <- df[,-c(1)]
      df <- df[-c(1),]
      #get rid of the column name containing X, meaning they don't carry proper information
      df <- df %>% select(-contains("X"))

      #organise the row information
      tempRow$drugbank_id <- drugs_df$drugbank_id[i]
      tempRow$Name <- drugs_df$name[i] %>% toupper
      tempRow$chembl_id <- drugs_df$chembl_id[i]
      tempRow$Ka <- df[which(grepl("Ka",df$Parameter))[1],"Value"] %>% parse_number
      tempRow$Ka_unit <- gsub(" ", "",df[which(grepl("Ka",df$Parameter))[1],"Unit"], fixed = TRUE)%>% toupper
      tempRow$Tmax <- df[which(grepl("Tmax",df$Parameter))[1],"Value"] %>% parse_number
      tempRow$Tmax_unit <- gsub(" ", "",df[which(grepl("Tmax",df$Parameter))[1],"Unit"], fixed = TRUE)%>% toupper
      tempRow$'Bioavailability (%)' <- df[which(grepl("Bioavailability",df$Parameter))[1],"Value"]%>% parse_number
    }
    
  }else{
    tempRow$drugbank_id <- drugs_df$drugbank_id[i]
    tempRow$Name <- drugs_df$name[i] %>% toupper
    tempRow$chembl_id <- drugs_df$chembl_id[i]
    tempRow$Ka <- NA
    tempRow$Ka_unit <- NA
    tempRow$Tmax <- NA
    tempRow$Tmax_unit <- NA
    # tempRow$Administration <- NA
    # tempRow$Dose <- NA
    # tempRow$Dose_unit <- NA
    tempRow$'Bioavailability (%)' <- NA
  }
  if(!is.na(drugs_df$protein_binding[i])){
    response <- get_response(user_input = paste0("Can you extract protein binding value from", 
                                                 drugs_df$protein_binding[i] %>% clean_text, "with only number and without the natural language reply?"))
    tempRow$"Protein_binding" <- response$choices$message$content %>% parse_number
  }else{
    tempRow$"Protein_binding" <- NA
  }
  tmaxDF <- rbind(tmaxDF, as_tibble_row(tempRow))
}

####clean up the dataset based on the hillucination 
for (i in 1:nrow(drugs_df)){
  tempRow <- tmaxDF[tmaxDF$drugbank_id== drugs_df$drugbank_id[i],]
  if(nrow(tempRow)!=0){
    if(drugs_df$protein_binding[i]=="" &&drugs_df$absorption[i]==""){
      tmaxDF <- tmaxDF[(tmaxDF$drugbank_id!= drugs_df$drugbank_id[i]), ]
    }
  }
}
colnames(tmaxDF)[8] <- "Bioavailability" 
tmaxDF <- tmaxDF %>% filter_at(vars(Ka, Tmax, Bioavailability, Protein_binding),all_vars(!is.na(.)))
for(i in 1:nrow(tmaxDF)){
    if(tmaxDF$Bioavailability[i] <=1){
    tmaxDF$Ka[i] <- NA
    tmaxDF$Ka_unit[i] <- NA
    tmaxDF$Tmax[i] <- NA
    tmaxDF$Tmax_unit[i] <- NA
    tmaxDF$Bioavailability[i] <- NA
  }
}
write.csv(tmaxDF, "C:\\Database\\drug_bio_all.csv", row.names = FALSE)
dbWriteTable(conn = mydb, name = "Drug_PK_Other", value = tmaxDF, overwrite = TRUE)

############################### new combine lombardo 03182025
library(xml2)
library(dplyr)
library(purrr)
library(stringr)

# Read the XML file
pg <-read_xml("C:\\Database\\drugbank_all_full_database\\full database.xml")

# Get the namespaces
namespaces <- xml_ns(pg)

# Function to extract drug information
extract_drug_info <- function(drug_node) {
  list(
    drugbank_id = xml_text(xml_find_first(drug_node, ".//d1:drugbank-id[@primary='true']", namespaces)),
    name = xml_text(xml_find_first(drug_node, ".//d1:name", namespaces)),
    description = xml_text(xml_find_first(drug_node, ".//d1:description", namespaces)),
    groups = paste(xml_text(xml_find_all(drug_node, ".//d1:group", namespaces)), collapse = "; "),
    atc_codes = paste(xml_text(xml_find_all(drug_node, ".//d1:atc-code", namespaces)), collapse = "; "),
    categories = paste(xml_text(xml_find_all(drug_node, ".//d1:category", namespaces)), collapse = "; "),
    mechanism_of_action = xml_text(xml_find_first(drug_node, ".//d1:mechanism-of-action", namespaces)),
    pharmacodynamics = xml_text(xml_find_first(drug_node, ".//d1:pharmacodynamics", namespaces)),
    absorption = xml_text(xml_find_first(drug_node, ".//d1:absorption", namespaces)),
    half_life = xml_text(xml_find_first(drug_node, ".//d1:half-life", namespaces)),
    route_of_elimination = xml_text(xml_find_first(drug_node, ".//d1:route-of-elimination", namespaces)),
    volume_of_distribution = xml_text(xml_find_first(drug_node, ".//d1:volume-of-distribution", namespaces)),
    clearance = xml_text(xml_find_first(drug_node, ".//d1:clearance", namespaces)),
    protein_binding = xml_text(xml_find_first(drug_node, ".//d1:protein-binding", namespaces)),
    cas_id = xml_text(xml_find_first(drug_node, ".//d1:cas-number", namespaces)),
    chembl_id = xml_text(xml_find_first(drug_node, ".//d1:external-identifier[d1:resource='ChEMBL']//d1:identifier", namespaces))
  )
}

# Find all drug nodes
drug_nodes <- xml_find_all(pg, "//d1:drug", namespaces)


# Process drug nodes in chunks
chunk_size <- 1000
drug_chunks <- split(drug_nodes, ceiling(seq_along(drug_nodes) / chunk_size))

results <- map(drug_chunks, function(chunk) {
  map_dfr(chunk, extract_drug_info)
})

# Combine results
drugs_df <- bind_rows(results)

# # Print the first few rows
# print(head(drugs_df))
drugs_df <- drugs_df[!is.na(drugs_df$drugbank_id),]

################ New Lombardo 2025-03-25
mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP-COMPUTE-demo\\Data\\PPP_db.sqlite")
a <- dbReadTable(mydb, "Drug_PK_Property")
library(readxl)
# 1352 drugs
df.eva <- readxl::read_excel("C:\\Database\\Lombardo2018\\Supplemental_82966_revised_corrected.xlsx", sheet = 1)
df.eva$Name <- toupper(df.eva$Name)
colnames(df.eva)[2] <- "cas_id"

df.eva.new <- merge(df.eva, drugs_df, by="cas_id")
df.eva.new.vd <- df.eva.new[!is.na(df.eva.new$`human VDss (L/kg)`),]
df.eva.new.vdcl <- df.eva.new.vd[!is.na(df.eva.new.vd$`human CL (mL/min/kg)`),]
df.eva.new.vdcl$'vd_unit' <- 'L/kg'
df.eva.new.vdcl$'cl_unit' <- 'mL/min/kg'
dfnew <- df.eva.new.vdcl[,c('drugbank_id', 'Name', 'chembl_id', 'human VDss (L/kg)', 'vd_unit', 'human CL (mL/min/kg)', 'cl_unit')]
colnames(dfnew)[1] <- "Drugbank_id"
colnames(dfnew)[4] <- "volume_of_distribution"
colnames(dfnew)[6] <- "clearance"
dfnew$volume_of_distribution <- dfnew$volume_of_distribution*70
dfnew$clearance <- dfnew$clearance*60*70/1000
dfnew$vd_unit <- "L"
dfnew$cl_unit <- "L/h"
anew <- rbind(dfnew, a)
dbWriteTable(conn = mydb, name = "Drug_PK_Property", value = anew, overwrite = TRUE)
dbDisconnect(conn = mydb)


########################## New Mamada 2021 ##################
library(DBI)
mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP-COMPUTE-demo\\Data\\PPP_db.sqlite")
dbListTables(mydb)

a <- dbReadTable(mydb, "Drug_PK_Property")
b <- dbReadTable(mydb, "Drug_PK_Other")
library(readxl)
# 1352 drugs
df.eva <- readxl::read_excel("C:\\Database\\Mamada2021\\11030_2021_10186_MOESM3_ESM_clean.xlsx", sheet = 1,skip = 1)
colnames(df.eva)[1] <- "name"
df.name <- drugs_df[,c(1,2,16)] #getting only the drugbank_id, drug_name and chembl_id
aa <- merge(df.name, df.eva, by.y = "name")
aa <- aa[,c(2,1,3,5,6,7,8)]
aaa <- data.frame(Drugbank_id = aa$drugbank_id,        
                  Rb = aa$Rb_Human
                  )
a.check <- merge(a,aaa,by = "Drugbank_id", all.x = TRUE) #1420 compounds

bb <- aa[,c(1,2,3,4,5)] #new column of blood to plasma and fp
bb$fp_Human <- (1-bb$fp_Human)*100
colnames(bb)[5] <- "Protein_binding"
bb.pb <- data.frame(drugbank_id = bb$drugbank_id,
                    Name = toupper(bb$name),
                    chembl_id = bb$chembl_id,
                    Bioavailability = NA,
                    Protein_binding = bb$Protein_binding,
                    Rb_human = bb$Rb_Human)

b <- b[,c(1,2,3,6,7)]
b <- cbind(b, data.frame(Rb_human = NA))
b.new <- rbind(bb.pb, b)

dbWriteTable(conn = mydb, name = "Drug_PK_Property", value = a.new, overwrite = TRUE)
dbWriteTable(conn = mydb, name = "Drug_PK_Other", value = b.new, overwrite = TRUE)
dbDisconnect(conn = mydb)


########################################curation##########################################
library(DBI)
mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP-COMPUTE-demo\\Data\\PPP_db.sqlite")
pkRef <- dbReadTable(mydb, "Drug_PK_Property")



#####remdesivir, nirmatrelvir, COLCHICINE,HYDROXYCHLOROQUINE,LOPINAVIR,OSELTAMIVIR,ZANAMIVIR,amantadine,BALOXAVIR MARBOXIL,RIMANTADINE
drugNo <- c("CHEMBL4065616","CHEMBL4802135","CHEMBL107","CHEMBL1535","CHEMBL729","CHEMBL1229","CHEMBL222813","CHEMBL660","CHEMBL4297503","CHEMBL959")

pkRef[1854,] <- pkRef[1853,]
pkRef[1854,]$Drugbank_id <- "DB01601"
pkRef[1854,]$Name <- "LOPINAVIR"
pkRef[1854,]$chembl_id <- "CHEMBL729"
pkRef[1854,]$volume_of_distribution <- 16.9
pkRef[1854,]$vd_unit <- "L"
pkRef[1854,]$clearance <- 6
pkRef[1854,]$cl_unit <- "L/h"
pkRef[1854,]$Rb <- 0.98

pkRef[1855,] <- pkRef[1853,]
pkRef[1855,]$Drugbank_id <- "DB00198"
pkRef[1855,]$Name <- "OSELTAMIVIR"
pkRef[1855,]$chembl_id <- "CHEMBL1229"
pkRef[1855,]$volume_of_distribution <- 23
pkRef[1855,]$vd_unit <- "L"
pkRef[1855,]$clearance <- 18.8
pkRef[1855,]$cl_unit <- "L/h"
pkRef[1855,]$Rb <- 0.42

pkRef[1856,] <- pkRef[1853,]
pkRef[1856,]$Drugbank_id <- "DB00478"
pkRef[1856,]$Name <- "RIMANTADINE"
pkRef[1856,]$chembl_id <- "CHEMBL959"
pkRef[1856,]$volume_of_distribution <- 727
pkRef[1856,]$vd_unit <- "L"
pkRef[1856,]$clearance <- 4.3*70
pkRef[1856,]$cl_unit <- "L/h"
pkRef[1856,]$Rb <- 0.4

####################################Add Lombardo###################################################
library(readxl)
mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP-COMPUTE-demo\\Data\\PPP_db.sqlite")
pkRef <- dbReadTable(mydb, "Drug_PK_Property")
# 1352 drugs
df.eva <- readxl::read_excel("C:\\Database\\Lombardo2018\\Supplemental_82966_revised_corrected.xlsx", sheet = 1)
df.eva$Name <- toupper(df.eva$Name)
colnames(df.eva)[2] <- "cas_id"
dfClean <- df.eva[ lapply(df.eva$Name, function(x) {grepl(x,unique(pkRef$Name))%>% any}) %>% unlist,]
dfClean$`human VDss (L/kg)` <- dfClean$`human VDss (L/kg)`*70
dfClean$`human CL (mL/min/kg)` <- dfClean$`human CL (mL/min/kg)`*70/1000*60
colnames(dfClean)[4:5] <- c("Vd", "CL")
dfClean <- dfClean[!is.na(dfClean$Vd),]
dfClean <- dfClean[!is.na(dfClean$CL),]

df.ma <- readxl::read_excel("C:\\Database\\Mamada2021\\11030_2021_10186_MOESM3_ESM_clean.xlsx", sheet = 1,skip = 1)
colnames(df.ma)[1] <- "name"
df.ma$name <- toupper(df.ma$name)
df.ma$`in vivo CL_(L/hr/kg)_Human` <- df.ma$`in vivo CL_(L/hr/kg)_Human`*70
df.ma$`in vivo Vd_(L/kg)_Human` <- df.ma$`in vivo Vd_(L/kg)_Human`*70
colnames(df.ma)[5:6] <- c("CL", "Vd")
df.ma <- df.ma[ lapply(df.ma$name, function(x) {grepl(x,unique(pkRef$Name))%>% any}) %>% unlist,]

pkRef$Source <- NA
pkRef$doi <- NA
for(i in 1:nrow(pkRef)){
  tempRow <- dfClean[(pkRef[i,]$Name== dfClean$Name),]
  tempMa <- df.ma[(pkRef[i,]$Name== df.ma$name),]
  
  if(nrow(tempRow)!=0){
    if(tempRow$Vd==pkRef[i,]$volume_of_distribution && tempRow$CL==pkRef[i,]$clearance){
      pkRef[i,]$Source <- "Lombardo et al. 2018"
      pkRef[i,]$doi <- "10.1124/dmd.118.082966"
    }

  }
  if(nrow(tempMa)!=0){
    if(tempMa$Vd==pkRef[i,]$volume_of_distribution && tempMa$CL==pkRef[i,]$clearance){
      pkRef[i,]$Source <- "Mamada et al. 2021"
      pkRef[i,]$doi <- "10.1007/s11030-021-10186-7"
    }
  }
}
for(i in 1:nrow(pkRef)){
  if(is.na(pkRef[i,]$Source)){
    pkRef[i,]$Source <- "DrugBank v5.1.12"
    pkRef[i,]$doi <- "10.1093/nar/gkx1037"
  }
}

dbWriteTable(conn = mydb, name = "Drug_PK_Property", value = pkRef, overwrite = TRUE)
dbDisconnect(conn = mydb)


##########################rule-based ka#################################
library(xml2)
library(dplyr)
library(purrr)
library(stringr)
mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP-COMPUTE-demo\\Data\\PPP_db.sqlite")
pkRef <- dbReadTable(mydb, "Drug_PK_Property")
drugs_df <- read.csv("C:\\Database\\drugbank_all_full_database\\drugbank_data.csv")

# add the protein binding from lombardo to fill in the NA value
colnames(dfClean)[6] <- "fu"
for(i in 1:nrow(pkRef)){
  tempRow <- dfClean[(pkRef[i,]$Name== dfClean$Name),]
  
  if(nrow(tempRow)!=0){
    if(pkRef[i,]$Source == "Lombardo et al. 2018"){
      if(is.na(pkRef[i,]$Rb)){
        pkRef[i,]$Rb <- 1-tempRow$fu
      }
    }
    
  }
}

#extract the tmax from the drugbank
tmaxCheck <- dbReadTable(mydb, "Drug_PK_Other")

drugs_df <- drugs_df[!is.na(drugs_df$absorption),]
drugs_df <- drugs_df[drugs_df$absorption!="",]
# Replace each word with its digit
word2num <- c(
  "zero" = "0",
  "one"  = "1",
  "two"  = "2",
  "three"= "3",
  "four" = "4",
  "five" = "5",
  "six"  = "6",
  "seven"= "7",
  "eight"= "8",
  "nine" = "9"
)
for (w in names(word2num)) {
  drugs_df$absorption <- gsub(paste0("\\b", w, "\\b"), word2num[[w]], drugs_df$absorption, ignore.case = TRUE)
}

tmaxExtra <- c()
for (i in 1:nrow(drugs_df)){
  tempRow <- c()
  tempRow$Drugbank_id <- drugs_df[i,]$drugbank_id
  tempRow$Name <- toupper(drugs_df[i,]$name)
  tempRow$Chembl_id <- drugs_df[i,]$chembl_id
  
  clean_text <- gsub("<[^>]+>", "", drugs_df[i,]$absorption)
  clean_text <- tolower(clean_text)
  
  matches <- regexec(
    "(ka)[^0-9]*([0-9]+\\.?[0-9]*(?:e[+-]?[0-9]+)?)(?:\\s*to\\s*([0-9]+\\.?[0-9]*))?\\s*([a-zA-Z/]+)?",
    clean_text
  )
  parts <- regmatches(clean_text, matches)
  
  # Extract keyword, number(s), unit
  keyword <- sapply(parts, function(x) if (length(x) >= 2) x[2] else NA)
  num    <- as.numeric(sapply(parts, function(x) if (length(x) >= 3) x[3] else NA))
  units   <- sapply(parts, function(x) if (length(x) >= 5) x[5] else NA)
  
  if(is.na(keyword)){
    matches <- regexec(
      "(tmax)[^0-9]*([0-9]+\\.?[0-9]*(?:e[+-]?[0-9]+)?)(?:\\s*(?:to|-)\\s*([0-9]+\\.?[0-9]*))?\\s*([a-zA-Z/]+)?",
      clean_text
    )
    parts <- regmatches(clean_text, matches)
    
    # Extract keyword, number(s), unit
    keyword <- sapply(parts, function(x) if (length(x) >= 2) x[2] else NA)
    num    <- as.numeric(sapply(parts, function(x) if (length(x) >= 3) x[3] else NA))
    units   <- sapply(parts, function(x) if (length(x) >= 5) x[5] else NA)
  }
  if(is.na(keyword)){
    matches <- regexec(
      "(cmax)[^0-9]*([0-9]+\\.?[0-9]*(?:e[+-]?[0-9]+)?)(?:\\s*(?:to|-)\\s*([0-9]+\\.?[0-9]*))?\\s*([a-zA-Z/]+)?",
      clean_text
    )
    parts <- regmatches(clean_text, matches)
    
    # Extract keyword, number(s), unit
    keyword <- sapply(parts, function(x) if (length(x) >= 2) x[2] else NA)
    num    <- as.numeric(sapply(parts, function(x) if (length(x) >= 3) x[3] else NA))
    units   <- sapply(parts, function(x) if (length(x) >= 5) x[5] else NA)
  }
  
  tempRow$keyword <- keyword
  tempRow$tmax <- num
  tempRow$unit <- units
  tempRow <- as_tibble(tempRow )
  tmaxExtra <- add_row(tempRow, tmaxExtra)
}

# get rid of na
tmaxExtra <- tmaxExtra[!is.na(tmaxExtra$keyword),]
tmaxExtra <- tmaxExtra[tmaxExtra$unit!="",]
tmaxExtra <- tmaxExtra[!is.na(tmaxExtra$Chembl_id),]

tmaxExtra1 <- tmaxExtra[grepl("h|min", tmaxExtra$unit),] # only get hour and min
tmaxExtra1 <- tmaxExtra1[!grepl("which", tmaxExtra1$unit),] # get rid of which

# curation
tmaxExtra1[308,]$keyword <- "tmax"
tmaxExtra1[419,]$unit <- "/h"

write.csv(tmaxExtra1, "C:\\Database\\ka_results.csv", row.names = FALSE)

# combine the tmaxExtra1 with the pkRef
kaDF <- merge(pkRef, tmaxExtra1, by.x = c("Drugbank_id", "Name"), all.x = TRUE)
for(i in 1:nrow(kaDF)){
  if(!is.na(kaDF[i,]$keyword) && (kaDF[i,]$unit == "min" || kaDF[i,]$unit == "minutes" )){
    kaDF[i,]$tmax <- kaDF[i,]$tmax/60.0
    kaDF[i,]$unit <- "h"
  }
}

tmaxEst <- function(sol1, drug1){
  ode <- "    Vc <- tv.Vc
    C_centr <- centr/Vc * fu # free drug concentration
    CL <-  tv.CL ## This is coded as a variable in the model
    ke <- CL/Vc
    effDrug <- C_centr/(EC50+C_centr)
    
    d/dt(depot) <- -Ka*depot
    d/dt(centr) <- Ka*depot*FBio - ke*centr
    d/dt(auc)   <- C_centr #adding AUC into the rxode
    auc(0) <- 0"
  Params <- c(
    
    tv.CL = drug1$clearance,         # L/d: PMCID: PMC8308800  PMID: 34358081
    tv.Vc = drug1$volume_of_distribution,            # L: PMCID: PMC8308800  PMID: 34358081
    fu = 1,     
    FBio = 1,
    Ka = sol1,
    EC50 = 3,
    hill  = 1
  )
  IC <- c(0,0,0)
  model <- rxode2(model = ode)
  ev <- eventTable(amount.units = "mg", time.units = "hours")
  ev$add.dosing(dose = 100, nbr.doses = 1, dosing.to = "depot")   # dose goes into depot (gut)
  ev$add.sampling(seq(0, 30, by = 0.25))                          # quarter-hourly samples to 48h
  
  # 3) solve using the default ini parameter values
  out <- rxSolve(model, Params, ev, IC)
  
  result <- out[out$C_centr == max(out$C_centr),]
  return(result$time %>% as.numeric)
}
f <- function(x, a, t) {
  (x-a)*t-log(x/a)
}

kaDF$ka <- NA
kaDF$ka_unit <- "/h"
for(i in 872:nrow(kaDF)){
  if(!is.na(kaDF[i,]$keyword) && kaDF[i,]$keyword != "ka"){
    ke <- kaDF[i,]$clearance/kaDF[i,]$volume_of_distribution
    
    avalue <- ke
    tvalue <- kaDF[i,]$tmax
    
    checkKe1 <- ke-1e-8
    checkKe2 <- ke+1e-8
    init <- checkKe1
    if(f(1e-300,avalue,tvalue)*f(checkKe1,avalue,tvalue)<0){
      init <- checkKe1
    }else{
      if(f(1e-300,avalue,tvalue)*f(checkKe2,avalue,tvalue)<0){
        init <- checkKe2
      }else{
        # Here both init values are resulting in f function larger than 0
        # ke is the only solution to put it in
        kaDF[i,]$ka <- ke
        next
      }
    }


    sol1 <- uniroot(f, lower = 1e-300, upper = init, a = avalue, t = tvalue)$root
    sol2 <- uniroot(f, lower = init, upper = 1e3, a = avalue, t = tvalue)$root
    
    t1 <- suppressWarnings(tmaxEst(sol1, kaDF[i,]))
    t2 <- suppressWarnings(tmaxEst(sol2, kaDF[i,]))
    
    if(abs(t1-tvalue)>abs(t2-tvalue)){
      kaDF[i,]$ka <- sol2
    }else{
      kaDF[i,]$ka <- sol1
    }
  }else{
    # if it is already ka or NA, we copy this to the ka column
    kaDF[i,]$ka <- kaDF[i,]$tmax
  }
}

kaDF$Chembl_id <- NULL
# kaDF$keyword <- NULL
# colnames(kaDF)[12] <- "ka"
# colnames(kaDF)[13] <- "ka_unit"

#lopinavir
kaDF[927,]$bioavailability <- 0.25
kaDF[927,]$ka <- 0.3550347
kaDF[927,]$ka_unit <- "/h"
#remdesivir
kaDF[1725,]$bioavailability <- 0.1 # doi:10.1016/j.ijpharm.2022.121739
kaDF[1725,]$ka <- 0.7924764
kaDF[1725,]$ka_unit <- "/h"
#nirmatrelvir
kaDF[1835,]$bioavailability <- 0.52 # doi:10.1016/j.ijpharm.2022.121739


dbWriteTable(conn = mydb, name = "Drug_PK_Property", value = kaDF, overwrite = TRUE)
dbDisconnect(conn = mydb)
