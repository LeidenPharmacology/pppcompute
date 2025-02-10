#' It is a global file to define the static values for the shiny app usage

# drugPhaseList <- c("Approved", "Phase III", "Phase II","Phase I", "Pre-clinical")
drugPhaseList <- c("Approved")

#' Read the static dataset for SARS-CoV-2 for each clinical phases
df.SARSCoV2.4 <- read.csv("C:\\pkpd-modeling\\PPP_demo\\Data\\SARS-CoV-2_4")
df.SARSCoV2.3 <- read.csv("C:\\pkpd-modeling\\PPP_demo\\Data\\SARS-CoV-2_3")
df.SARSCoV2.2 <- read.csv("C:\\pkpd-modeling\\PPP_demo\\Data\\SARS-CoV-2_2")
df.SARSCoV2.1 <- read.csv("C:\\pkpd-modeling\\PPP_demo\\Data\\SARS-CoV-2_1")
df.SARSCoV2.0.5 <- read.csv("C:\\pkpd-modeling\\PPP_demo\\Data\\SARS-CoV-2_0")

#' Read the static dataset for HIV for each clinical phases
df.HIV.4 <- read.csv("C:\\pkpd-modeling\\PPP_demo\\Data\\SARS-CoV-2_4")
df.HIV.3 <- read.csv("C:\\pkpd-modeling\\PPP_demo\\Data\\SARS-CoV-2_3")
df.HIV.2 <- read.csv("C:\\pkpd-modeling\\PPP_demo\\Data\\SARS-CoV-2_2")
df.HIV.1 <- read.csv("C:\\pkpd-modeling\\PPP_demo\\Data\\SARS-CoV-2_1")
df.HIV.0.5 <- read.csv("C:\\pkpd-modeling\\PPP_demo\\Data\\SARS-CoV-2_0")

#' Read the virus name dataset and the chembl_virus dataset
df.virus <- read.csv("C:\\pkpd-modeling\\PPP.platform\\Data\\virus_name.csv")
# if(!exists('df.virus.chembl') && is.data.frame(get('df.virus.chembl'))){
#   df.virus.chembl <- read.csv("C:\\pkpd-modeling\\PPP.platform\\data\\chembl_virus.csv")
# }
