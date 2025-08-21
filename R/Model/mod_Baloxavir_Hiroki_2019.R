## Meta data
mod_meta <- list(
  drug = "Baloxavir",
  is.prodrug = F, #if the model is built for prodrug or not 
  n.cmt = 3, # number of compartments
  is.covariate = TRUE, # FALSE = no covariate;
  population = "adult and adolescent patients", # patient population
  route = "Oral", # IV; Oral; 
  author = "Hiroki", # last name of the first author
  year = "2019", # year of publication
  DOI = "DOI: 10.1016/j.xphs.2018.12.005",
  journal = "Journal of pharmaceutical sciences", # write in full
  description = "Developed using data from adults and adolescents with influenza and healthy subjects following oral administration. Two‑compartment model with first-order absorption including lag time and first-order elimination, incorporating body weight, race, ALT, gender and food status as covariates, and interindividual variability on CL, Vc, Vp and Ka."
)

mod_settings <- list(
  prodrug = c(), # leave blank if absent
  cmt_dosing = c("depot"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  covariate = list(
    name = c("BW","RACE","ALT","GENDER","FOOD"),
    normalization = c(64.8,0,17,0,0),
    unit = c("kg","","U/L","","")
  ), # if mod_meta$is.covariate = FALSE
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)

mod_unit <- list(
  tv.CL = "L/h",
  tv.Vc = "L",
  tv.Q  = "L/h",
  tv.Vp  = "L",
  tv.ka  = "1/h",
  tv.alag = "h",
  tv.BW.CL  = "L/h",
  tv.BW.Vc  = "L",
  tv.BW.Q   = "L/h",
  tv.BW.Vp  = "L",
  tv.RACE.CL= "L/h",
  tv.RACE.Vc= "L",
  tv.ALT.CL = "L/h",
  tv.GENDER.ka= "1/h",
  tv.FOOD.F = "",
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.CL = 5.4, # L/h
    tv.Vc = 333, # L
    tv.Q  = 6.27,# L/h
    tv.Vp  = 212,# L
    tv.ka  = 1.1,# 1/h
    tv.alag = 0.32,# h
    tv.BW.CL  = 1.04,
    tv.BW.Vc  = 1.76,
    tv.BW.Q   = 0.473,
    tv.BW.Vp  = 0.642,
    tv.RACE.CL= 1.72,
    tv.RACE.Vc= 1.36,
    tv.ALT.CL = -0.115,
    tv.GENDER.ka= 0.613,
    tv.FOOD.F = 0.869,
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.CL + eta.Vc  ~ c(0.387^2,
                         0.177,0.548^2),
    eta.Vp ~ 0.222^2,
    eta.ka ~ 1.118^2
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd ~ c(0.134)#ng/mL
  )
)

## Model
mod <- rxode({

  ## Define random effects
  F1 <-  tv.FOOD.F^FOOD
  CL <-  tv.CL * exp(eta.CL) * (BW/64.8)^tv.BW.CL * tv.RACE.CL^RACE * (ALT/17)^tv.ALT.CL * F1
  Vc <-  tv.Vc  * exp(eta.Vc) * (BW/64.8)^tv.BW.Vc * tv.RACE.Vc^RACE * F1
  Q  <-  tv.Q                * (BW/64.8)^tv.BW.Q * F1
  Vp <-  tv.Vp * exp(eta.Vp) * (BW/64.8)^tv.BW.Vp * F1
  ka <-  tv.ka * exp(eta.ka) * tv.GENDER.ka^GENDER
  alag<- tv.alag
  fu <-  tv.fu

  ## Define model
  d/dt(depot) <- - ka*depot
  d/dt(centr) <-   ka*depot - centr*CL/Vc - centr*Q/Vc
  d/dt(peri)  <-                            centr*Q/Vc - peri*Q/Vp
    
  ## Define output
  DV ~ centr/Vc + add.sd
  
  C_centr <- centr/Vc
})



