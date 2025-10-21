## Meta data
mod_meta <- list(
  drug = "Oseltamivir",
  is.prodrug = TRUE, #if the model is built for prodrug or not 
  n.cmt = 7, # number of compartments
  is.covariate = TRUE, # FALSE = no covariate;
  population = "volunteers", # patient population
  route = "Oral and IV", # IV; Oral; 
  author = "Rayner", # last name of the first author
  year = "2008", # year of publication
  DOI = "https://doi.org/10.1177/0091270008320317",
  journal = "Journal of Clinical Pharmacology", # write in full
  description = "Developed using data from healthy subjects following oral or IV administration. Two-compartment model for the parent and three-compartment model for the active metabolite, linked with a metabolism compartment, and a first-pass metabolism compartment, with first-order absorption, conversion and elimination, incorporating probenecid co-administration as covariate, and interindividual variability on Ka, metabolic clearance of the parent, conversion rate and metabolite clearance."
)

mod_settings <- list(
  prodrug = c(), # leave blank if absent
  cmt_dosing = c("depot"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  covariate = list(
    name = c("PBC"),
    normalization = c(0),
    unit = c()
  ), # if mod_meta$is.covariate = FALSE
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)
mod_unit <- list(
  tv.PCLM.OP = "L/h",
  tv.PCLU.OP = "L/h",
  tv.PV1.OP = "L",
  tv.KA.OP = "1/h",
  tv.PQ2.OP = "L/h",
  tv.PV2.OP = "L",
  tv.MCL.OC  = "L/h",
  tv.V1.OC   = "L",
  tv.Q2.OC   = "L/h",
  tv.V2.OC   = "L",
  tv.Q3.OC   = "L/h",
  tv.V3.OC   = "L"
)
## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.PCLM.OP = 133, # metabolic clearance of oseltamivir phosphate (L/h)
    tv.PCLU.OP = 23.9, # urinary clearance of oseltamivir phosphate (L/h)
    tv.PV1.OP = 12.4, # volume of distribution of oseltamivir phosphate (L)
    tv.KA.OP = 1.41, # absorption rate constant (1/h)
    tv.FX.OP = 0.215, # bioavailability
    tv.PQ2.OP = 71.3, # distribution clearance of oseltamivir phosphate (L/h)
    tv.PV2.OP = 225, # volume of distribution of oseltamivir phosphate (L)
    tv.KPMO.OP = 1.76 , # P-M conversionrate
    tv.MCL.OC  = 21.5,  # total elimination clearance of oseltamivir carboxylate (L/h)
    tv.V1.OC   = 12.4,  # volume of distribution of oseltamivir carboxylate (L)
    tv.Q2.OC   = 1.63,  # distribution clearance of oseltamivir carboxylate (L/h)
    tv.V2.OC   = 48.5,  # volume of distribution of oseltamivir carboxylate (L)
    tv.Q3.OC   = 6.14,  # distribution clearance of oseltamivir carboxylate (L/h)
    tv.V3.OC   = 6.14,  # volume of distribution of oseltamivir carboxylate (L)
    tv.PBC.PCLU= 0.353, # Probenecid effects of on PCLU
    tv.PBC.MCL = 0.442, # Probenecid effects of on MCL
    tv.PBC.MV1 = 0.353, # Probenecid effects of on MV1
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.PCLM.OP ~ 0.28^2,
    eta.KPMO.OP ~ 0.23^2,
    eta.KA.OP ~ 0.37^2,
    eta.MCL.OC ~ 0.186^2
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    prop.sd.OP ~ c(0.605),#OS
    prop.sd.OC ~ c(0.240)#OC
  )
)

## Model
mod <- rxode({
  ## Define covariate relationship
  #tv.V <- tv.V * (GFR/70)**tv.GFR
  
  ## Define random effects
  PBC.PCLU<-tv.PBC.PCLU
  PBC.MCL <-tv.PBC.MCL 
  PBC.MV1 <-tv.PBC.MV1 
  PCLU<-  tv.PCLU.OP * (1+PBC*PBC.PCLU)
  PV1 <-  tv.PV1.OP 
  FX  <-  tv.FX.OP 
  PQ2 <-  tv.PQ2.OP 
  PV2 <-  tv.PV2.OP 
  MV1 <-  tv.V1.OC   * (1+PBC*PBC.MV1)
  MQ2 <-  tv.Q2.OC   
  MV2 <-  tv.V2.OC  
  MQ3 <-  tv.Q3.OC  
  MV3 <-  tv.V3.OC  

  PCLM <-  tv.PCLM.OP * exp(eta.PCLM.OP)
  KPMO <-  tv.KPMO.OP * exp(eta.KPMO.OP)
  ka   <-  tv.KA.OP   * exp(eta.KA.OP) 
  MCL  <-  tv.PBC.MCL * exp(eta.MCL.OC) * (1+PBC*PBC.MCL)

  fu <- tv.fu

  ## Define model

  d/dt(depot) <- -ka*depot
  d/dt(P.cen) <-  ka*depot*FX    - P.cen*PCLM/PV1 - P.cen*PCLU/PV1 - P.cen*PQ2/PV1 + P.per*PQ2/PV2
  d/dt(P.per) <-                                                     P.cen*PQ2/PV1 - P.per*PQ2/PV2
  d/dt(PM)    <-  ka*depot*(1-FX)+ P.cen*PCLM/PV1 - KPMO*PM
  d/dt(M.cen) <-                                    KPMO*PM - M.cen*MQ3/MV1 - M.cen*MQ2/MV1 - M.cen*MCL/MV1
  d/dt(M.per2)<- -M.per2*MQ2/MV2                                            + M.cen*MQ2/MV1
  d/dt(M.per3)<- -M.per3*MQ3/MV3                                                            + M.cen*MCL/MV1

  ## Define output
  DV.OP   <-  P.cen/PV1 * (1 + prop.sd.OP)
  DV.OC   <-  M.cen/MV1 * (1 + prop.sd.OC)
  
  # 0801: for C_centr 
  C_centr <- M.cen/MV1*fu
})



