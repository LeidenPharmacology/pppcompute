## Meta data
mod_meta <- list(
  drug = "Remdesivir",
  is.prodrug = F, #if the model is built for prodrug or not 
  n.cmt = 1, # number of compartments
  is.covariate = TRUE, # FALSE = no covariate;
  population = "Adults with COVID-19 and renal dysfunction", # patient population
  route = "IV", # IV; Oral; 
  author = "Sukeishi", # last name of the first author
  year = "2021", # year of publication
  DOI = "https://doi.org/10.1002/psp4.12736",
  journal = "CPT: Pharmacometrics & Systems Pharmacology", # write in full
  description = "Developed using data from adults with COVID-19 and renal dysfunction. Only the active metabolite (GS-441524) was modelled. One-compartment model with first-order elimination, incorporating eGFR and age as covariates, and interindividual variability on CL and V."
)

mod_settings <- list(
  prodrug = c(), # leave blank if absent
  cmt_dosing = c("centr"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  covariate = list(
    name = c("eGFR","AGE"),
    normalization = c(74.7,72),
    unit = c("ml/min","Year")
  ), # if mod_meta$is.covariate = FALSE
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)

mod_unit <- list(
  tv.CL.Rem = "L/h",
  tv.V.Rem = "L",
  tv.eGFR = "", # 0805:there is no units from the paper
  tv.AGE  = "",
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.CL.Rem = 11.8, # RDV non-metabolism CL (L/h)
    tv.V.Rem = 382, # volume of distribution of GS compartment (L)
    tv.eGFR = 1.09 ,
    tv.AGE  = -0.429,
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.CL.Rem ~ 0.26^2,
    eta.V.Rem ~ 0.345^2
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    prop.sd ~ c(0.152)#Rem
  )
)

## Model
mod <- rxode({

  ## Define random effects
  if (AGE<75) {
    age<-0
  }else{
    age<-1
  }
  tv.CL <- tv.CL.Rem*(eGFR/74.7)**tv.eGFR
  tv.V <- tv.V.Rem*(1+tv.AGE*age)

  CL <-  tv.CL* exp(eta.CL.Rem) 
  V  <-  tv.V * exp(eta.V.Rem) 

  fu <- tv.fu

  ## Define model
  d/dt(centr) <- - centr * CL/V
    
  ## Define output
  DV ~ centr/V *(1+prop.sd)
  
  # 0801: for C_centr
  C_centr <- centr/V * fu
})



