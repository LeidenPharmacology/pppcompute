## Meta data
mod_meta <- list(
  drug = "Tenofovir",
  is.prodrug = TRUE, #if the model is built for prodrug or not 
  n.cmt = 4, # number of compartments
  is.covariate = TRUE, # FALSE = no covariate;
  population = "Healthy adults", # patient population
  route = "Oral", # IV; Oral; 
  author = "Ji", # last name of the first author
  year = "2024", # year of publication
  DOI = "https://doi.org/10.1002/cpdd.1340",
  journal = "Clinical Pharmacology in Drug Development", # write in full
  description = "Developed using data from healthy adults following oral administration. One‑compartment model for the parent and two-compartment model for the active metabolite, with transit-compartment absorption and first-order conversion and elimination, incorporating body weight, sex, and food status as covariates, and interindividual variability on mean transit time, n transit compartments, CL_parent, CL_metabolite and Vc_metabolite."
)
mod_settings <- list(
  prodrug = c("Tenofovirr"), # leave blank if absent
  cmt_dosing = c("depot"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  covariate = list(
    name = c("WT","GEND","FOOD"),
    normalization = c(60,0,0),
    unit = c("kg","male","fast")
  ), # if mod_meta$is.covariate = FALSE
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)

mod_unit <- list(
  tv.f   = "",
  tv.mtt = "h",
  tv.n   = "",
  tv.CL  = "L/h",
  tv.V   = "L",
  tv.CLm = "L/h",
  tv.Q   = "L/h",
  tv.Vcm = "L",
  tv.Vpm = "L",
  tv.GEND= "",
  tv.FOOD.f  = "",
  tv.FOOD.mtt= ="",
  tv.FOOD.CL  =  "",
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.f   = 1,
    tv.mtt = 0.569, #h
    tv.n   = 4.05,
    tv.CL  = 140,   #L/h
    tv.V   = 62.6,  #L
    tv.CLm = 52.9,  #L/h
    tv.Q   = 307,  #L/h
    tv.Vcm = 1360, #L
    tv.Vpm = 1030, #L
    tv.GEND= c(-0.337),#
    tv.FOOD.f  = c(-0.0444),
    tv.FOOD.mtt= c(-0.569),
    tv.FOOD.CL  =  0.417,
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.mtt ~ 0.595^2,
    eta.n ~ 1.426^2,
    eta.CL ~ 0.322^2,
    eta.V ~ 0.487^2,
    eta.CLm + eta.Vcm ~ c(0.236^2,
                          0.798^2, 0.262^2)
                          
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.taf  ~ 1.39,  #nM
    prop.taf ~ 0.302, #%
    add.tfv  ~ 1.20,#nM
    prop.tfv ~ 0.0823#%
  )
)

## Model
mod <- rxode({
  ## Define random effects

  f   <-  tv.f   * (1+tv.FOOD.f^FOOD)
  mtt <-  tv.mtt * (1+tv.FOOD.mtt^FOOD)*exp(eta.mtt)
  n   <-  tv.n   * exp(eta.n)
  CL  <-  tv.CL  * (1 + tv.GEND^GEND)*(1+tv.FOOD.CL^FOOD)*exp(eta.CL)
  V   <-  tv.V   * exp(eta.V) 
  CLm <-  tv.CLm * (WT/60)^0.75 * exp(eta.CLm)
  Q   <-  tv.Q   * (WT/60)^0.75
  Vcm <-  tv.Vcm * WT/60 * exp(eta.Vcm)
  Vpm <-  tv.Vpm * WT/60
  fu <- tv.fu

  ## Define model
  f<-1
  ktr <- (n+1)/mtt
  d/dt(depot) <- transit(n,mtt,f) - ktr*depot
  d/dt(centr.taf) <-                ktr*depot - centr.taf*CL/V
  d/dt(centr.tfv) <-                            centr.taf*CL/V - centr.tfv*Q/Vcm + peri.tfv*Q/Vpm - centr.tfv*CLm/Vcm
  d/dt(peri.tfv)  <-                                             centr.tfv*Q/Vcm - peri.tfv*Q/Vpm
  
  ## Define output
  C_TAF <- centr.taf/V * (1+prop.taf) + add.taf
  C_TFV <- centr.tfv/Vcm * (1+prop.tfv) + add.tfv
  
  C_centr <- centr.tfv/Vcm
})



