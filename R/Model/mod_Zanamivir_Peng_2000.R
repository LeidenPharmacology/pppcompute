## Meta data
mod_meta <- list(
  drug = "Zanamivir",
  is.prodrug = FALSE, #if the model is built for prodrug or not 
  n.cmt = 1, # number of compartments
  is.covariate = FALSE, # FALSE = no covariate;
  population = "Adults with experimental or naturally occuring influenza", # patient population
  route = "Intranasal and oral", # IV; Oral; 
  author = "Peng", # last name of the first author
  year = "2000", # year of publication
  DOI = "https://doi.org/10.1177/00912700022008900",
  journal = "Journal of Clinical Pharmacology", # write in full
  description = "Developed using data from adults with experimental or naturally occuring influenza following intranasal or oral administration. One-compartment model with first-order absorption and elimination. Covariates and interindividual variability could not be extracted from the publication."
)

mod_settings <- list(
  prodrug = c(""), # leave blank if absent
  cmt_dosing = c("depot"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  covariate = list(), # if mod_meta$is.covariate = FALSE
  # when mod_meta$is.covariate = TRUE, use the below code
  # covariate = list(
  #   name = c("WGT", "AGE", "CLCR"),
  #   # normalization is the value that a covariate is normalized to
  #   # You should use the value reported in the publication
  #   # This is often the median or mean value of the patient population in their study
  #   normalization = c(70, 21, 95),
  #   unit = c("kg", "year", "ml/min/1.73m2")
  # ),
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)

mod_unit <- list(
  tv.RB = "",
  tv.ka = "1/h",
  tv.CL = "L/h",
  tv.Vc = "L",
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.RB = 1, # relative bioavailability
    tv.ka = 2.1, # absorption rate constant (/h)
    tv.CL = 34.4, # apparent OP clearance (L/h)
    tv.Vc = 121, # volume of distribution of central compartment (L)
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    # eta.f ~ 0^2,
    eta.ka ~ 0^2,
    eta.V ~ 0^2,
    eta.CL ~ 0^2
    # # or omega blocks
    # eta.CLp + eta.CLm ~ c(0.201^2,
    #                       0.0987, 0.383^2),
    # eta.Vp + eta.Vcm ~ c(0.637^2,
    #                       0.218, 0.653^2)
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd + prop.sd ~ c(0,
                         0, 0)
  )
)

## Model
mod <- rxode({
  
  ## Define random effects
  ka <-  tv.ka * exp(eta.ka)
  CL <-  tv.CL * exp(eta.CL) 
  V <-  tv.Vc * exp(eta.V) 
  fu <- tv.fu
  RB  <- tv.RB
  
  ## Define model
  
  d/dt(depot) <- -ka*depot
  f(depot) <- RB
  d/dt(centr) <- ka*depot - CL/V*centr
  
  ## Define output
  C_centr <- centr/V * fu
  C_centr_wt_res <- C_centr * (1 + prop.sd) + add.sd
})



