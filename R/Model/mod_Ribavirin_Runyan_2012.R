## Meta data
mod_meta <- list(
  drug = "Ribavirin",
  is.prodrug = F, #if the model is built for prodrug or not 
  n.cmt = 2, # number of compartments
  is.covariate = F, # FALSE = no covariate;
  population = "Patients with chronic hepatitis C", # patient population
  route = "Subcutaneous", # IV; Oral; 
  author = "Jin", # last name of the first author
  year = "2012", # year of publication
  DOI = "https://doi.org/10.1208/s12248-012-9368-z",
  journal = "The AAPS Journal", # write in full
  description = "Developed using data from patients with chronic hepatitis C following subcutaneous administration. Two-compartment model with first-order absorption and elimination, incorporating race as covariate, and interindividual variability on CL, Vc and Vp."
)


mod_settings <- list(
  prodrug = c(), # leave blank if absent
  cmt_dosing = c("depot"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  covariate = list(
    name = c("BW","RACE"),
    normalization = c(73,0),
    unit = c("kg","African American")
  ), # if mod_meta$is.covariate = FALSE
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)

mod_unit <- list(
  tv.ka = "1/h",
  tv.CL = "L/h",
  tv.Vc = "L",
  tv.Q = "L/h",
  tv.Vp = "L",
  tv.RACE = "",
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.ka = 0.86, # (/h)
    tv.CL = 19.00, # (L/h)
    tv.Vc = 1130, # (L)
    tv.Q = 38.6, #L/h
    tv.Vp = 4020, # (L)
    tv.RACE = 1.5, # RACE=1 for Caucasian Americans,RACE=0 for African American
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.CL ~ 0.37^2,
    eta.Vc ~ 0.32^2,
    eta.Vp ~ 0.68^2

  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd ~ c(0.03)
  )
)

## Model
mod <- rxode({
  ## Define random effects
  tv.CL <- tv.CL * (BW/75)^0.75
  tv.Vc <- tv.Vc * (BW/75)^1 * tv.RACE^RACE
  
  ka <-  tv.ka
  CL <-  tv.CL * exp(eta.CL)
  Vc <-  tv.Vc * exp(eta.Vc) 
  Q  <-  tv.Q
  Vp <-  tv.Vp * exp(eta.Vp)
  
  fu <- tv.fu

  ## Define model
  d/dt(depot) <- -ka*depot
  d/dt(centr) <-  ka*depot- centr*CL/Vc - centr*Q/Vc
  d/dt(peri1) <-                        + centr*Q/Vc - centr*Q/Vp
    
  ## Define output
  C_centr <- centr/Vc+add.sd
})



