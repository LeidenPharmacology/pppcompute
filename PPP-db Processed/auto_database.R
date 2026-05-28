#automatic data update from public databases

library(RSQLite)

# Connect to the SQLite database
con <- dbConnect(RSQLite::SQLite(), "C:\\Database\\ChEMBL\\chembl_34\\chembl_34_sqlite\\chembl_34.db")

#Here is the compound information table. Only contains the drug with the chemical properties.
df.para <- dbGetQuery(con, "SELECT DISTINCT 
    parent.chembl_id AS compound_id,
    parent.pref_name AS Name,
    md.max_phase,
    cp.cx_most_apka AS pKa,
    cp.cx_most_bpka AS pKb,
    cp.cx_logp AS logP,
    cp.cx_logd AS logD,
    cp.RO3_PASS AS RO3_PASS,
    cp.MW_FREEBASE AS MW,
    cp.full_mwt AS full_MW,
    cp.hba AS H_bond_acceptors,
    cp.hbd AS H_bond_donors,
    cp.psa AS polar_surface_area,
    cp.rtb AS rotatable_bonds,
    cp.aromatic_rings,
    cp.molecular_species,
    cp.heavy_atoms
FROM molecule_dictionary md
JOIN molecule_hierarchy mh ON md.molregno = mh.molregno
JOIN molecule_dictionary parent ON mh.parent_molregno = parent.molregno
JOIN activities a ON md.molregno = a.molregno
JOIN assays ass ON a.assay_id = ass.assay_id
JOIN target_dictionary t ON ass.tid = t.tid
LEFT JOIN activity_properties ap ON a.activity_id = ap.activity_id
LEFT JOIN compound_properties cp ON parent.molregno = cp.molregno
LEFT JOIN compound_records cr ON parent.molregno = cr.molregno
LEFT JOIN source src ON cr.src_id = src.src_id
LEFT JOIN compound_structures cs ON parent.molregno = cs.molregno
WHERE md.max_phase = 4 
GROUP BY parent.molregno
ORDER BY md.max_phase DESC, parent.pref_name;")
colnames(df.para)[2] <- "Name"
colnames(df.para)[1] <- "chembl_id"


#newwwwwwwwwww query to inlucde IC EC Emax at the same time
### 01/14/2025 used code for IC50/EC50
df.new.para <- dbGetQuery(con, "SELECT DISTINCT 
    parent.chembl_id AS chembl_id,
    parent.pref_name AS Name,
    md.max_phase,
    cr.compound_key AS PubChem_CID,
    t.pref_name AS target_names,
    ass.assay_type,
    ass.description AS assay_info,
    a.standard_type,
    a.standard_value,
    a.standard_units,
    ap.type,
    ap.relation,
    ap.value,
    ap.units,
    cp.MW_FREEBASE AS MW,
    cp.full_mwt AS full_MW,
    docs.chembl_id AS document_chembl_id,
    docs.journal AS journal,
    docs.year AS year,
    docs.volume AS volume,
    docs.issue AS issue,
    docs.first_page AS first_page,
    docs.last_page AS last_page,
    docs.pubmed_id AS pubmed_id,
    docs.doi AS doi
FROM molecule_dictionary md
JOIN molecule_hierarchy mh ON md.molregno = mh.molregno
JOIN molecule_dictionary parent ON mh.parent_molregno = parent.molregno
JOIN activities a ON md.molregno = a.molregno
JOIN assays ass ON a.assay_id = ass.assay_id
JOIN target_dictionary t ON ass.tid = t.tid
JOIN 
    docs ON ass.doc_id = docs.doc_id
LEFT JOIN activity_properties ap ON a.activity_id = ap.activity_id

LEFT JOIN compound_properties cp ON parent.molregno = cp.molregno
LEFT JOIN compound_records cr ON parent.molregno = cr.molregno
LEFT JOIN source src ON cr.src_id = src.src_id
LEFT JOIN compound_structures cs ON parent.molregno = cs.molregno
WHERE md.max_phase = 4 AND a.standard_type IN ('EC50', 'IC50', 'Emax') AND ass.type = 'F';")
# 9354784 entries about EC50, IC50 and Emax
nrow(df.new.para)
write.csv(df.new.para, "C:\\Database\\ChEMBL\\ec50ic50withAllType.csv", row.names = FALSE)
# 9354784 entries, 2009 compounds
dfNew1 <- df.new.para[df.new.para$chembl_id %in% df.para$chembl_id,]
# get virus out of the assay
dfNew2 <- c()
for (i in 1:nrow(df.virus.name)){
  temp1 <- dfNew1[grepl(df.virus.name[i, 'Virus'], dfNew1$assay_info),]
  temp2 <- dfNew1[grepl(df.virus.name[i, 'Virus.Name'], dfNew1$assay_info),]
  temp1 <- temp1[grepl('SID', temp1$PubChem_CID),]
  temp2 <- temp2[grepl('SID', temp2$PubChem_CID),]
  dfNew2[[i]] <- rbind(temp1, temp2)
}
dfNew3 <- c()
id <- 1
for (i in 1:nrow(df.virus.name)){
  if(nrow(dfNew2[[i]])!=0){
    dfNew3[[id]] <- dfNew2[[i]]
    dfNew3[[id]]$Virus <- df.virus.name[i, 'Virus']
    dfNew3[[id]]$Virus.Name <- df.virus.name[i, 'Virus.Name']
    id <- id+1
  }
}
# 63543 entries, 44 virus, 1101 compounds
dfNew4 <- do.call(rbind, dfNew3)

#need to be checked afterwards when it needs to be updated.
write.csv(df.para, "C:\\Database\\ChEMBL\\chembl_data.csv", row.names = FALSE)
df.para <- read.csv("C:\\Database\\ChEMBL\\chembl_data.csv")

##dig Emax and EC50 with the reference and without target
query <- "SELECT 
    md.chembl_id AS id,
    md.pref_name AS compound_name,
    parent_md.chembl_id AS compound_id,
    parent_md.pref_name AS parent_compound_name,
    act.standard_type,
    act.standard_value,
    act.standard_units,
    act.type,
    act.value,
    act.units,
    act.pchembl_value,
    ass.description AS assay_description,
    td.pref_name AS target_name,
    docs.chembl_id AS document_chembl_id,
    docs.journal AS journal,
    docs.year AS year,
    docs.volume AS volume,
    docs.issue AS issue,
    docs.first_page AS first_page,
    docs.last_page AS last_page,
    docs.pubmed_id AS pubmed_id,
    docs.doi AS doi
FROM 
    activities act
JOIN 
    assays ass ON act.assay_id = ass.assay_id
JOIN 
    molecule_dictionary md ON act.molregno = md.molregno
JOIN 
    molecule_hierarchy mh ON md.molregno = mh.molregno
LEFT JOIN 
    molecule_dictionary parent_md ON mh.parent_molregno = parent_md.molregno
JOIN 
    target_dictionary td ON ass.tid = td.tid
JOIN 
    docs ON ass.doc_id = docs.doc_id
WHERE 
    act.standard_type IN ('EC50', 'IC50', 'Emax')
    AND act.standard_relation = '=';"
result.ref <- dbGetQuery(con, query)
write.csv(result.ref, "C:\\Database\\ChEMBL\\chembl_ecic50.csv", row.names = FALSE)
result.ref <- read.csv("C:\\Database\\ChEMBL\\chembl_ecic50.csv")

#####################################################################
# Check the virus in assay or not
checkDF <- c()
checkDF <- lapply(1:nrow(result.ref), function(i){
  tempRow <- result.ref[i,]
  tempRlt <- c()
  if (grepl("viral", tempRow$assay_description) || grepl("virus", tempRow$assay_description)){
    tempRlt <- tempRow
  }
  return(tempRlt)
})
#another approach to get the antiviral bioassay
tempCheck <- c()
id <- 1
for (i in 1:length(checkDF)){
  tempDF <- checkDF[[i]]
  if (!is.null(tempDF)){
    # tempDF$target_names <- dfVirus$Virus[i]
    tempCheck[[id]] <- tempDF
    id <- id+1
  }
}
df.tempCheck <- do.call("rbind", tempCheck)
colnames(df.tempCheck)[1] <- "compound_id"
colnames(df.tempCheck)[1] <- "id"

dfpara.virus <- c()
dfpara.virus <- lapply(1:nrow(dfVirus), function(x){
  tempVirus <- dfVirus$Virus[x]
  tempDF <- df.tempCheck[grepl(tempVirus, df.tempCheck$target_name),]
  
  tempVirus2 <- dfVirus$Virus.Name[x]
  tempDF2 <- df.tempCheck[grepl(tempVirus2, df.tempCheck$target_name),]
  
  tempDF <- rbind(tempDF, tempDF2)
  tempDF$target_names <- rep(tempVirus, nrow(tempDF))
  return(tempDF)
})

tempCheck <- c()
id <- 1
for (i in 1:length(dfpara.virus)){
  tempDF <- dfpara.virus[[i]]
  if (!is.null(tempDF)){
    tempCheck[[id]] <- tempDF
    id <- id+1
  }
}
df.final.virus <- do.call("rbind", tempCheck)
df.para.Virus <- df.final.virus
# ######################################################################################################
#read the DrugVirus_info list
library(openxlsx)
library(dplyr)
library(stringr)
virusName <- read.xlsx("C:\\Database\\DrugVirus_info\\DrugVirus_BSA.xlsx",sheet = 1)

dfVirus <- virusName[!duplicated(virusName[,c('Virus')]),]
dfVirus <- dfVirus %>% select(Virus, Virus.Name, Viral.disease, Virus.Family, Virus.Group)
dfVirus <- dfVirus[order(dfVirus$Virus, decreasing = FALSE),]

#save the virus name and the virus information
virus.unique <- df.final.virus$target_names %>% unique %>% sort
df.virus.name <- c()
for (i in 1:length(virus.unique)){
  tempDF <- dfVirus[dfVirus$Virus==virus.unique[i],]
  df.virus.name <- rbind(df.virus.name, tempDF)
}
write.csv(df.virus.name, "C:\\pkpd-modeling\\PPP.platform\\data\\virus_name.csv", row.names = FALSE)

#extra virus information
query <- "SELECT *
FROM
    target_dictionary td
JOIN 
  
WHERE
    td.target_type = 'ORGANISM'
    AND (
        LOWER(td.pref_name) LIKE '%virus%'
        OR LOWER(td.organism) LIKE '%virus%'
        OR LOWER(td.organism) LIKE '%viridae%'
    )
ORDER BY
    td.organism;"
virus.Extra <- dbGetQuery(con, query)

query <- "SELECT * 
  FROM target_dictionary 
LIMIT 10;"
virus.Extra <- dbGetQuery(con, query)



# create a sqlite file
library(DBI)
mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP.platform\\Data\\PPP_virus_drug.sqlite")
dbWriteTable(conn = mydb, name = "Approved_Drug", value = df.para)

# dfNew <- dfVirus[dfVirus$Virus%in%virusList,]
dbWriteTable(conn = mydb, name = "Virus_Info", value = df.virus.name, overwrite = TRUE)

dbWriteTable(conn = mydb, name = "Bioassay_Info", value = df.para.Virus)
dbRemoveTable(conn = mydb, name = "Bioassay_Info")

dbWriteTable(conn = mydb, name = "Bioassay_Full", value = df.final.virus, overwrite = TRUE)

dbListTables(conn = mydb)

# 2384 drugs
df.para <- dbReadTable(conn = mydb, name = "Approved_Drug")
df.drug.final <- df.para[,c(1,2,3,4,5,6,7,9,10,11,12,13)]
colnames(df.drug.final)[5] <- "virus_names" 
# 1195343 entry of bioassay values
df.final.virus <- dbReadTable(mydb, "Bioassay_Full")
# 64 virus
df.virus.name <- dbReadTable(mydb, "Virus_Info")

a <- dbReadTable(mydb, "Drug_PK_Property")

###### The recognition of the unit is not working properly, maybe change to case insensitive
b <- c()
for (i in 1:nrow(a)){
  tempDrug <- a[i,]
  # tempDrug$vd_unit <- toupper(tempDrug$vd_unit)
  
  j <- 1
  # Volume of distribution adjustments
  if (grepl("kg|Kg|70", tempDrug$vd_unit[j])) {
    tempDrug$volume_of_distribution[j] <- tempDrug$volume_of_distribution[j] * 70
  }
  if (grepl("ML", tempDrug$vd_unit[j])) {
    tempDrug$volume_of_distribution[j] <- tempDrug$volume_of_distribution[j] / 1000
  }
  if (grepl("M2|M<sup>|M^", tempDrug$vd_unit[j])) {
    skin <- ifelse(grepl("73", tempDrug$vd_unit[j]), 1.73, 2)
    tempDrug$volume_of_distribution[j] <- tempDrug$volume_of_distribution[j] * skin
  }
  
  # Clearance adjustments
  if (grepl("mL", tempDrug$cl_unit[j])) {
    tempDrug$clearance[j] <- tempDrug$clearance[j] / 1000
  }
  if (grepl("min", tempDrug$cl_unit[j])) {
    tempDrug$clearance[j] <- tempDrug$clearance[j] * 60
  }
  if (grepl("/d|day", tempDrug$cl_unit[j])) {
    tempDrug$clearance[j] <- tempDrug$clearance[j] / 24
  }
  if (grepl("kg|Kg|70", tempDrug$cl_unit[j])) {
    tempDrug$clearance[j] <- tempDrug$clearance[j] * 70
  }
  if (grepl("m2|m<sup>|m^", tempDrug$cl_unit[j])) {
    skin <- ifelse(grepl("73", tempDrug$cl_unit[j]), 1.73, 2)
    tempDrug$clearance[j] <- tempDrug$clearance[j] * skin
  }
  
  # Set units after all adjustments
  tempDrug$vd_unit <- "L"
  tempDrug$cl_unit <- "L/h"
  
  # Update the group in tempGroup
  b <- rbind(b, tempDrug)
}

mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP-COMPUTE-demo\\Data\\PPP_db.sqlite")
dbWriteTable(conn = mydb, name = "Approved_Drug", value = df.drug.final)
dbWriteTable(conn = mydb, name = "Virus_Info", value = df.virus.name, overwrite = TRUE)
dbWriteTable(conn = mydb, name = "Bioassay_Full", value = df.final.virus, overwrite = TRUE)
dbWriteTable(conn = mydb, name = "Bioassay_Virus_Drug", value = dfNew4, overwrite = TRUE)
dbDisconnect(conn = mydb)


mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP-COMPUTE-demo\\Data\\PPP_db.sqlite")
aa <- dbReadTable(mydb, "Approved_Drug")

oa <- read.csv("C:\\pkpd-modeling\\Drug_List_Virus.csv")
write.csv(x = aae.new, file = "C:\\pkpd-modeling\\Left_Drug.csv")


#################################################0903-Check for case##############################
con <- dbConnect(RSQLite::SQLite(), "C:\\Database\\ChEMBL\\chembl_34\\chembl_34_sqlite\\chembl_34.db")
mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\PPP-COMPUTE-demo\\Data\\PPP_db.sqlite")
#####remdesivir, nirmatrelvir, IVERMECTIN,COLCHICINE,HYDROXYCHLOROQUINE,LOPINAVIR,OSELTAMIVIR,ZANAMIVIR,amantadine,BALOXAVIR MARBOXIL,RIMANTADINE
drugNo <- c("CHEMBL4065616","CHEMBL4802135","CHEMBL1200633","CHEMBL107","CHEMBL1535","CHEMBL729","CHEMBL1229","CHEMBL222813","CHEMBL660","CHEMBL4297503","CHEMBL959")

library(stringdist)
vRec <- dbReadTable(mydb, "Virus_Info")
bioR <- dbReadTable(mydb, "Bioassay_Virus_Drug")
finalRecord <- c()
for(i in 1:length(drugNo)){
  newRecord <- dbGetQuery(con, paste0("SELECT DISTINCT 
    parent.chembl_id AS chembl_id,
    parent.pref_name AS Name,
    md.max_phase,
    cr.compound_key AS PubChem_CID,
    t.pref_name AS target_names,
    ass.assay_type,
    ass.description AS assay_info,
    a.standard_type,
    a.standard_value,
    a.standard_units,
    ap.type,
    ap.relation,
    ap.value,
    ap.units,
    cp.MW_FREEBASE AS MW,
    cp.full_mwt AS full_MW,
    docs.chembl_id AS document_chembl_id,
    docs.journal AS journal,
    docs.year AS year,
    docs.volume AS volume,
    docs.issue AS issue,
    docs.first_page AS first_page,
    docs.last_page AS last_page,
    docs.pubmed_id AS pubmed_id,
    docs.doi AS doi
FROM molecule_dictionary md
JOIN molecule_hierarchy mh ON md.molregno = mh.molregno
JOIN molecule_dictionary parent ON mh.parent_molregno = parent.molregno
JOIN activities a ON md.molregno = a.molregno
JOIN assays ass ON a.assay_id = ass.assay_id
JOIN target_dictionary t ON ass.tid = t.tid
JOIN docs ON ass.doc_id = docs.doc_id
LEFT JOIN activity_properties ap ON a.activity_id = ap.activity_id

LEFT JOIN compound_properties cp ON parent.molregno = cp.molregno
LEFT JOIN compound_records cr ON parent.molregno = cr.molregno
LEFT JOIN source src ON cr.src_id = src.src_id
LEFT JOIN compound_structures cs ON parent.molregno = cs.molregno
WHERE md.max_phase = 4 AND a.standard_type IN ('EC50', 'IC50', 'Emax') AND parent.chembl_id = '",drugNo[i],"';"))
  newRecord <- newRecord[is.na(newRecord$type),]
  

  newRecord$Virus <- NA
  newRecord$Virus.Name <- NA
  for (i in 1:nrow(newRecord)){
    num <- which(grepl(toupper(newRecord[i,]$target_names), toupper(vRec$Virus.Name)))
    if(identical(num, integer(0))){
      num <- which(grepl(toupper(newRecord[i,]$target_names), toupper(vRec$Virus)))
    }
    if(length(num)>1){
      num <- num[1]
    }
    if(!identical(num, integer(0))){
      newRecord[i,]$Virus <- vRec[num,]$Virus
      newRecord[i,]$Virus.Name <- vRec[num,]$Virus.Name
    }
  }
  
  newRecord1 <- newRecord[!is.na(newRecord$Virus),]
  finalRecord <- rbind(finalRecord, newRecord1)
}

all(colnames(finalRecord) == colnames(bioR))
bioR1 <- rbind(finalRecord, bioR)

dbWriteTable(conn = mydb, name = "Bioassay_Virus_Drug", value = bioR1, overwrite = TRUE)
dbDisconnect(mydb)
