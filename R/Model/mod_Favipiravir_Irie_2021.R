## Meta data
mod_meta <- list(
  drug = "Favipiravir",
  is.prodrug = FALSE, 
  n.cmt = 1, 
  is.covariate = TRUE, 
  population = "COVID-19", 
  route = "Oral", # although not specified in publication
  author = "Irie",
  year = "2021", 
  DOI = "https://doi.org/10.1002/psp4.12685",
  journal = "CPT: Pharmacometrics & Systems Pharmacology" ,
  description = "Developed using data from adults with COVID-19 following oral administration. One‑compartment model with first-order elimination, incorporating dose, ventilation status and BSA as covariates, and interindividual variability on CL."
)

mod_settings <- list(
  prodrug = NA,
  cmt_dosing = "centr", 
  covariate = list(
    name = c("DOSE", "IMV", "BSA"),
    normalization = c(600, "Not ventilated", 1.72), # alternatives: IMV=1 --> Invasive mechanical ventilation; 
    unit = c("mg", "Binary", "m2")
  ),
  type_output = "Total", 
  fu = 1 
)

mod_unit <- list(
  tv.f = "", # fixed to 1 so all parameters are apparent
  tv.CL = "L/h", # clearance  (L/h)
  tv.V = "L", # volume of distribution (L)
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.f = 1, # fixed to 1 so all parameters are apparent
    tv.CL = 5.11, # clearance  (L/h)
    tv.V = 41.6, # volume of distribution (L)
    tv.fu = mod_settings$fu 
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.f ~ 0,
    eta.CL ~ 0.355,
    eta.V ~ 0
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd + prop.sd ~ c(sqrt(0.764), # Note: likely reported in ug/mL in publication
                         0, sqrt(0.749))
  )
)

## Model
mod <- rxode({
  ## Define covariate relationships
  tv.CL <- tv.CL * (DOSE/600)**-0.61 * 1.71**IMV * (BSA/1.72)**2.22
  
  ## Define random effects
  f <- tv.f * exp(eta.f)
  CL <- tv.CL * exp(eta.CL) 
  V <- tv.V * exp(eta.V)
  fu <- tv.fu

  ## Define model
  d/dt(centr) <- -CL/V*centr 

  ## Define output
  C_centr <- centr/V * fu
  C_centr_wt_res <- C_centr * (1 + prop.sd) + add.sd 
})



