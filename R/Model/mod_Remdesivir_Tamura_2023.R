## Meta data
mod_meta <- list(
  drug = "Remdesivir",
  is.prodrug = TRUE, # GS-441524 is major metabolite and active compound
  n.cmt = 2, # including prodrug
  is.covariate = TRUE, 
  population = "Adults with COVID-19", 
  route = "IV", 
  author = "Tamura",
  year = "2023", 
  DOI = "https://doi.org/10.1002/psp4.12936",
  journal = "CPT: Pharmacometrics & Systems Pharmacology",
  description = "Developed using data from adults with COVID-19 following IV administration. One-compartment models for both the parent and the active metabolite (GS‐441524), with first-order conversion and elimination, no covariates, and interindividual variability on CL_metabolite and V_metabolite."
)

mod_settings <- list(
  prodrug = "Remdesivir",
  cmt_dosing = "centr.p", 
  covariate = list(
    name = "eGFR",
    normalization = 68,
    unit = "ml/min/1.73m2"
  ),
  type_output = "Total", 
  fu = 1 
)

mod_unit <- list(
  tv.f = "", 
  tv.CL.p = "L/h",
  tv.CL.pm = "L/h",
  tv.CL.m = "L/h",
  tv.V.p = "L",
  tv.V.m = "L",
  tv.fu = "" 
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.f = 1, 
    tv.CL.p = 4.69, # clearance prodrug (L/h); fixed from Humeniuk et al. PMID: 32589775
    tv.CL.pm = 51.8, # metabolic clearance from parent to metabolite (L/h); fixed from Humeniuk et al. PMID: 32589775
    tv.CL.m = 11.0, # apparent clearance of metabolite (L/h)
    tv.V.p = 73.4, # volume of distribution prodrug (L); fixed from Humeniuk et al. PMID: 32589775
    tv.V.m = 271, # apparent distribution volume of metabolite (L)
    tv.fu = mod_settings$fu 
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.f ~ 0,
    eta.CL.p ~ 0,
    eta.CL.pm ~ 0,
    eta.CL.m + eta.V.m ~ c(0.185,  
                           0.240, 0.338),
    eta.V.p ~ 0
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd + prop.sd ~ c(0,
                         0, sqrt(0.0378))
  )
)

## Model
mod <- rxode({
  ## Define covariate relationship
  tv.CL.m <- tv.CL.m * (eGFR/68)**0.745
  
  ## Define random effects
  f <- tv.f * exp(eta.f)
  CL.p <- tv.CL.p * exp(eta.CL.p) 
  CL.pm <- tv.CL.pm * exp(eta.CL.pm) 
  CL.m <- tv.CL.m * exp(eta.CL.m)
  V.p <- tv.V.p * exp(eta.V.p)
  V.m <- tv.V.m * exp(eta.V.m)
  fu <- tv.fu

  ## Define model
  d/dt(centr.p) <- -(CL.p+CL.pm)/V.p*centr.p 
  d/dt(centr.m) <- CL.pm/V.p*centr.p*291.26/602.58 - CL.m/V.m*centr.m 

  ## Define output
  C_centr.p <- centr.p/V.p * fu 
  C_centr.m <- centr.m/V.m * fu 
  C_centr.m_wt_res <- C_centr.m * (1 + prop.sd) + add.sd 
  
  C_centr <- centr.m/V.m * fu 
})



