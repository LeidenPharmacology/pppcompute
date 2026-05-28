#rm(list=ls())
#includeds cal for log D for adipose tissue
library(reshape2)
library(DBI)
# Drug properties
############ 0325 example
Fractions <- read.csv('C:\\pkpd-modeling\\pppcompute\\from lung PBPK model\\human tissue composition data.csv', sep = ";", dec = '.')  # OBS! NOt human but Rat!!!
mydb <- dbConnect(RSQLite::SQLite(), "C:\\pkpd-modeling\\pppcompute\\R\\Data\\PPP_db.sqlite")
d <- dbReadTable(mydb, "Approved_Drug")

df.lom <- read.csv("C:\\Database\\Lombardo2018\\full_dataset_drugbank.csv")
df.mama <- readxl::read_excel("C:\\Database\\Mamada2021\\11030_2021_10186_MOESM3_ESM_clean.xlsx", sheet = 1,skip = 1)
colnames(df.mama)[1] <- "Name"
df.mama$Name <- toupper(df.mama$Name)
df.name <- d[,c(1,2,16)] #getting only the drugbank_id, drug_name and chembl_id
df.mama <- merge(df.name, df.mama, by.y = "Name")

tissueDF <- c()
for(i in 1:nrow(d)){
  tempTable <- c()
  if(!(is.na(d$pKa[i])||is.na(d$pKb[i])||is.na(d$logP[i]))){
    iFUP <- 1
    t.lom <- df.lom[df.lom$chembl_id==d[i,]$chembl_id,] %>% na.omit
    if(nrow(t.lom)!=0){
      iFUP <- t.lom$'fraction.unbound..in.plasma..fu.'
    }
    iRB <- 0.7
    t.mama <- df.mama[df.mama$chembl_id==d[i,]$chembl_id,] %>% na.omit
    if(nrow(t.mama)!=0){
      iRB <- t.mama$Rb_Human
    }
    
    if(is.na(d$logP[i])){
      tempTable <- gatherTissueCoefficient(d$pKa[i], d$pKb[i], d$logP[i], Fractions = Fractions, fup = iFUP, rb = iRB)
    }else{
      tempTable <- gatherTissueCoefficient(d$pKa[i], d$pKb[i], d$logP[i], d$logD[i], Fractions = Fractions, fup = iFUP, rb = iRB)
    }
    tempTable <- cbind(d$chembl_id[i], tempTable)
    tissueDF <- rbind(tissueDF, tempTable)
  }
}
## Update the PPP-db
colnames(tissueDF)[1] <- "chembl_id" #714 
dbWriteTable(conn = mydb, name = "Drug_Tissue_Partition", value = tissueDF, overwrite = TRUE)
dbDisconnect(conn = mydb)


###################################################
# function to calculate the passive tissue partition
gatherTissueCoefficient <- function(pkaA,pkaB,LogP,LogD = NULL,Fractions = Fractions, fup = 1, rb = 0.7){
  if ((pkaA > pkaB & pkaB != 0) | pkaA == 0){                     #rearranging the filled in pka's
    pka1 = pkaB
    pka2 = pkaA
  } else {
    pka1 = pkaA 
    pka2 = pkaB
  }
  
  
  
  # partitioning octanol:water
  #logP <- 0.28   # ---- Drugbank, accessed 19-02-2019
  P <- 10^LogP   ##### might be better off put somewhere else, as it is just calculated from logP
  
  #vegtable oil:water partioning 
  if(is.null(LogD)){
    LogD = 1.115*LogP - 1.35 
  }
  
  
  # physiological properties
  
  # parameters for the drug behaviour in blood
  H <- 0.45    # hematocrit, estimated by: ----- Poulin, P., & Theil, F. P. (2002) Prediction of pharmacokinetics prior to in vivo studies. 1. Mechanism-based prediction of volume of distribution
  CRb <- rb  # concentration ratio red blood cells / plasma ---- Imawaka, H.et al. (2009). Prediction of Human Bioavailability from Human Oral Administration Data and Animal Pharmacokinetic Data Without Data from Intravenous Administration of Drugs in Humans
  fup <- fup  # fraction unbound of drug in plasma ---- Turnidge, J. (1999). Pharmacokinetics and Pharmacodynamics of Fluoroquinolones
  
  # affinity constant of the drug for red blood cells compared to plasma ---- Rowland, M. & Tozer, T (1995) Clinical Pharmacokinetics: Concenpts and Application
  kpubc <- (H - 1 + CRb)/(fup * H)
  
  # set pH values ---- Rodgers, T. et al. (2004) Physiologically Based Pharmacokinetic Modeling 1: Predicting the Tissue Distribution of Moderate-to-Strong Bases
  php  <- 7.4     #pH Plasma                      
  phbc <- 7.22    #pH blood cells  
  
  # fractional tissue volumes for blood cells ---- Rodgers, T., & Rowland, M. (2007). Mechanistic approaches to volume of distribution predictions: Understanding the processes
  fiwbc <- 0.63       ### fraction of intracellular water of blood cells 
  fnlbc <- 0.0012     ### fraction of neutral lipids of blood cells
  fnpbc <- 0.0033     ### fraction of neutral phospholipids of blood cells
  APbc <- 0.57        ### concentration of acidic phospholipids in blood cells (mg/g)
  
  # fractional tissue volumes for blood plasma ---- Rodgers, T., & Rowland, M. (2007). Mechanistic approaches to volume of distribution predictions: Understanding the processes
  fnlp <- 0.0032   # fraction neutral lipids plasma
  fnpp <- 0.0021   # fraction neutral phospholipids plasma
  
  # reading file with organ composition data ---- Ye, M., Nagar, S., & Korzekwa, K. (2016). ---- and organ pH values ---- Schmitt, W. (2008). 
  
  colnames(Fractions)[colnames(Fractions)=='X'] <- 'Tissue'
  
  # making a new column for the partition coefficient in the dataframe
  Fractions$Partition.coefficient <- NA
  
  # Function to choose the right formula and calculate the partition coefficients ---- Rodgers, T. & Rowland, M. (2007).
  
  if (pka1 > 7 | pka2 > 7){
    
    if ((pka1 < 7 |pka2 < 7) & pka1 != 0 & pka2 != 0){                                #zwitter & basic half
      #calculation for 'zwitterions'
      
      for(tissue in Fractions$Tissue) {
        pH <- Fractions[Fractions$Tissue == tissue,'pH']
        
        LogD_STR = LogD - log10( 1 + 10^(-pka2+pH+pka1-pH))
        D = 10^LogD_STR
        #Calculation LogD*
        #calculation of the three ionisation factors
        X <- 10^(pka2 - pH) + 10^(pH - pka1)                 
        Y <- 10^(pka2 - php) + 10^(php - pka1)        
        Z <- 10^(pka2 - phbc) + 10^(phbc - pka1)
        
        
        if(tissue != "Adipose") {
          
          # affinity constant of the drug for acidic phospholipids (cannot be < 0)
          kaap <- (kpubc - (((1 + Z)/(1 + Y)) * fiwbc) - ((P * fnlbc + (0.3 * P + 0.7) * fnpp)/ (1 + Y))) * ((1 + Y)/(APbc * Z))
          if (kaap < 0) {kaap = 0}
          
          #calculation of the partition coefficients
          
          Fractions[Fractions$Tissue == tissue,'Partition.coefficient'] <- ((1 + X * Fractions[Fractions$Tissue == tissue,'Intracellular.water'])/(1 + Y)) + 
            Fractions[Fractions$Tissue == tissue,'Extracellular.water'] + 
            ((kaap * Fractions[Fractions$Tissue == tissue,"Tissue.conc..of.acidic.phospholipids"] * X)/(1 + Y)) + 
            ((P * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                (0.3 * P + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/(1 + Y))
          
          
        } else {
          kaap <- (kpubc - (((1 + Z)/(1 + Y)) * fiwbc) - ((D * fnlbc + (0.3 * D + 0.7) * fnpp)/ (1 + Y))) * ((1 + Y)/(APbc * Z))
          if (kaap < 0) {kaap = 0}
          
          #calculation of the partition coefficients
          
          Fractions[Fractions$Tissue == tissue,'Partition.coefficient'] <- ((1 + X * Fractions[Fractions$Tissue == tissue,'Intracellular.water'])/(1 + Y)) + 
            Fractions[Fractions$Tissue == tissue,'Extracellular.water'] + 
            ((kaap * Fractions[Fractions$Tissue == tissue,"Tissue.conc..of.acidic.phospholipids"] * X)/(1 + Y)) + 
            ((D * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                (0.3 * D + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/(1 + Y))
        }
      }
    } else { 
      if (pka1 == 0 | pka2 == 0) {                                                # basic part
        #calculation for 'monoprotic bases'
        
        for(tissue in Fractions$Tissue) {
          pH <- Fractions[Fractions$Tissue == tissue,'pH']
          
          #claculation LogD*
          LogD_STR = LogD - log10( 1 + 10^(pka2-pH))
          D = 10^LogD_STR
          
          #calculation of the three ionisation factors
          X <- 10^(pka1 - pH)
          Y <- 10^(pka1 - php)
          Z <- 10^(pka1 - phbc)           
          
          
          if(tissue != "Adipose") {
            
            # affinity constant of the drug for acidic phospholipids (cannot be < 0)
            kaap <- (kpubc - (((1 + Z)/(1 + Y)) * fiwbc) - ((P * fnlbc + (0.3 * P + 0.7) * fnpp)/ (1 + Y))) * ((1 + Y)/(APbc * Z))
            if (kaap < 0) {kaap = 0}
            
            #calculation of the partition coefficients
            Fractions[Fractions$Tissue == tissue,'Partition.coefficient'] <- ((1 + X * Fractions[Fractions$Tissue == tissue,'Intracellular.water'])/(1 + Y)) + 
              Fractions[Fractions$Tissue == tissue,'Extracellular.water'] + 
              ((kaap * Fractions[Fractions$Tissue == tissue,"Tissue.conc..of.acidic.phospholipids"] * X)/(1 + Y)) + 
              ((P * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                  (0.3 * P + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/(1 + Y))
            
            
            
          } else {
            #adipose tissue
            # affinity constant of the drug for acidic phospholipids (cannot be < 0)
            kaap <- (kpubc - (((1 + Z)/(1 + Y)) * fiwbc) - ((D * fnlbc + (0.3 * D + 0.7) * fnpp)/ (1 + Y))) * ((1 + Y)/(APbc * Z))
            if (kaap < 0) {kaap = 0}
            
            #calculation of the partition coefficients
            Fractions[Fractions$Tissue == tissue,'Partition.coefficient'] <- ((1 + X * Fractions[Fractions$Tissue == tissue,'Intracellular.water'])/(1 + Y)) + 
              Fractions[Fractions$Tissue == tissue,'Extracellular.water'] + 
              ((kaap * Fractions[Fractions$Tissue == tissue,"Tissue.conc..of.acidic.phospholipids"] * X)/(1 + Y)) + 
              ((D * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                  (0.3 * D + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/(1 + Y)) 
          }}
        
      } else {
        #calculation for 'diprotic bases'
        
        for(tissue in Fractions$Tissue) {
          pH <- Fractions[Fractions$Tissue == tissue,'pH']
          
          #calculation LogD*
          LogD_STR = LogD - log10( 1 + 10^(pka1-pH + pka2 - pH))
          D = 10^LogD_STR
          
          #calculation of the three ionisation factors
          X <- 10^(pka2 - pH) + 10^(pka1 +pka2 - 2 * pH) 
          Y <- 10^(pka2-php) + 10^(pka1 + pka2 - 2 * php) 
          Z <- 10^(pka2-phbc) + 10^(pka1 + pka2 - 2 * phbc)
          
          
          if(tissue != "Adipose") {
            
            # affinity constant of the drug for acidic phospholipids (cannot be < 0)
            kaap <- (kpubc - (((1 + Z)/(1 + Y)) * fiwbc) - ((P * fnlbc + (0.3 * P + 0.7) * fnpp)/ (1 + Y))) * ((1 + Y)/(APbc * Z))
            if (kaap < 0) {kaap = 0}
            
            #calculation of the partition coefficients
            Fractions[Fractions$Tissue == tissue,'Partition.coefficient'] <- ((1 + X * Fractions[Fractions$Tissue == tissue,'Intracellular.water'])/(1 + Y)) + 
              Fractions[Fractions$Tissue == tissue,'Extracellular.water'] + 
              ((kaap * Fractions[Fractions$Tissue == tissue,"Tissue.conc..of.acidic.phospholipids"] * X)/(1 + Y)) + 
              ((P * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                  (0.3 * P + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/(1 + Y))
          } else {
            #Adipose tissue P --> D
            # affinity constant of the drug for acidic phospholipids (cannot be < 0)
            kaap <- (kpubc - (((1 + Z)/(1 + Y)) * fiwbc) - ((D * fnlbc + (0.3 * D + 0.7) * fnpp)/ (1 + Y))) * ((1 + Y)/(APbc * Z))
            if (kaap < 0) {kaap = 0}
            
            #calculation of the partition coefficients
            Fractions[Fractions$Tissue == tissue,'Partition.coefficient'] <- ((1 + X * Fractions[Fractions$Tissue == tissue,'Intracellular.water'])/(1 + Y)) + 
              Fractions[Fractions$Tissue == tissue,'Extracellular.water'] + 
              ((kaap * Fractions[Fractions$Tissue == tissue,"Tissue.conc..of.acidic.phospholipids"] * X)/(1 + Y)) + 
              ((D * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                  (0.3 * D + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/(1 + Y))
          }}
        
      }}} else {                                                                          #acid half
        
        if (pka2 == 0) {                                
          #calculation for 'monoprotic acids'
          
          for(tissue in Fractions$Tissue) {
            pH <- Fractions[Fractions$Tissue == tissue,'pH']
            
            #LogD* calculation
            LogD_STR = LogD - log10( 1 + 10^(pH-pka1))
            D = 10^LogD_STR
            
            
            #calculation of the three ionisation factors
            X <- 10^(pH - pka1)
            Y <- 10^(php - pka1)
            Z <- 1                 # set to one because it is monoprotic, this way it does not interfere with the formula (or should it interfere? this part is about the binding to the blood cells which some types just dont)
            
            if(tissue != "Adipose") {
              
              
              #calculation of the partition coefficients
              Fractions[Fractions$Tissue == tissue,'Partition.coefficient'] <- ((X * Fractions[Fractions$Tissue == tissue,'Intracellular.water'])/ Y) + 
                Fractions[Fractions$Tissue == tissue, 'Extracellular.water'] + 
                ((P * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                    (0.3 * P + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/ Y) + 
                (((1/fup) - 1 - ((P * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                                    (0.3 * P + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/ Y)) * Fractions[Fractions$Tissue == tissue,'Albumin.ratio'])
            } else {
              #calculation of the partition coefficients
              Fractions[Fractions$Tissue == tissue,'Partition.coefficient'] <- ((X * Fractions[Fractions$Tissue == tissue,'Intracellular.water'])/ Y) + 
                Fractions[Fractions$Tissue == tissue, 'Extracellular.water'] + 
                ((D * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                    (0.3 * D + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/ Y) + 
                (((1/fup) - 1 - ((D * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                                    (0.3 * D + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/ Y)) * Fractions[Fractions$Tissue == tissue,'Albumin.ratio']) 
            } }
        } else {
          
          
          #calculation for 'diprotic acids'
          for(tissue in Fractions$Tissue) {
            pH <- Fractions[Fractions$Tissue == tissue,'pH']
            #calculation LogD*
            LogD_STR = LogD - log10( 1 + 10^(pH-pka1+pH- pka2))
            D = 10^LogD_STR
            
            #calculation of the three ionisation factors
            X <- 10^(pH - pka1) + 10^(2 * pH - pka1 - pka2)
            Y <- 10^(php - pka1) + 10^(2 * php - pka1 - pka2)
            Z <- 1
            
            if(tissue != "Adipose") {
              
              #calculation of the partition coefficients
              Fractions[Fractions$Tissue == tissue,'Partition.coefficient'] <- ((X * Fractions[Fractions$Tissue == tissue,'Intracellular.water'])/ Y) + 
                Fractions[Fractions$Tissue == tissue, 'Extracellular.water'] + 
                ((P * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                    (0.3 * P + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/ Y) + 
                (((1/fup) - 1 - ((P * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                                    (0.3 * P + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/ Y)) * Fractions[Fractions$Tissue == tissue,'Albumin.ratio'])
            } else {
              
              #calculation of the partition coefficients
              Fractions[Fractions$Tissue == tissue,'Partition.coefficient'] <- ((X * Fractions[Fractions$Tissue == tissue,'Intracellular.water'])/ Y) + 
                Fractions[Fractions$Tissue == tissue, 'Extracellular.water'] + 
                ((D * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                    (0.3 * D + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/ Y) + 
                (((1/fup) - 1 - ((D * Fractions[Fractions$Tissue == tissue,'Neutral.lipids'] + 
                                    (0.3 * D + 0.7) * Fractions[Fractions$Tissue == tissue,'Neutral.phospholipids'])/ Y)) * Fractions[Fractions$Tissue == tissue,'Albumin.ratio']) 
            }}
        }
      }
  return(Fractions)
}
  
  