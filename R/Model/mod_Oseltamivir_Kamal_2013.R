## Meta data
mod_meta <- list(
  drug = "Oseltamivir",
  is.prodrug = TRUE, #if the model is built for prodrug or not 
  n.cmt = 3, # number of compartments
  is.covariate = TRUE, # FALSE = no covariate;
  population = "Adults and children with influenza and healthy subjects", # patient population
  route = "Oral", # IV; Oral; 
  author = "Kamal", # last name of the first author
  year = "2013", # year of publication
  DOI = "https://doi.org/10.1128/AAC.02438-12",
  journal = "Antimicrobial Agents and Chemotherapy", # write in full
  description = "Developed using data from adults and children with influenza and healthy subjects following oral administration. Two‑compartment model for the parent and one-compartment model for the active metabolite with first-order absorption, conversion and elimination, incorporating body weight, CrCl and age as covariates, and interindividual variability on all structural model parameters."
)

mod_settings <- list(
  prodrug = c("Oseltamivir (OP)"), # leave blank if absent
  cmt_dosing = c("depot"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  # covariate = list(), # if mod_meta$is.covariate = FALSE
  # when mod_meta$is.covariate = TRUE, use the below code
  covariate = list(
    name = c("WGT", "AGE", "CLCR"),
    # normalization is the value that a covariate is normalized to
    # You should use the value reported in the publication
    # This is often the median or mean value of the patient population in their study
    normalization = c(70, 21, 95),
    unit = c("kg", "year", "ml/min/1.73m2")
  ),
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)
mod_unit <- list(
  tv.ka = "1/h",
  tv.CLp = "L/h",
  tv.Vcp = "L",
  tv.CLd = "L/h",
  tv.Vp = "L",
  tv.CLm = "L/h",
  tv.Vcm = "L"
)
## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.f = 0.8, # bioavailability oseltamivir
    tv.ka = 0.775, # absorption rate constant (/h)
    tv.CLp = 519, # apparent OP clearance (L/h)
    tv.Vcp = 421, # volume of distribution of central compartment (L)
    tv.CLd = 120, # apparent OP distribution clearance (L/h)
    tv.Vp = 2800, # volume of distribution of the peripheral compartment (L)
    tv.CLm = 20.7, # OC clearance (L/h)
    tv.Vcm = 238, # OC central volume of distribution (L)
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    # eta.f ~ 0^2,
    eta.ka ~ 0.307^2,
    eta.Vcp ~ 0.693^2,
    eta.CLd ~ 0.621^2,
    # or omega blocks
    eta.CLp + eta.CLm ~ c(0.421^2,
                          0.0987, 0.383^2),
    eta.Vp + eta.Vcm ~ c(0.637^2,
                          0.218, 0.653^2)
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd + prop.sd ~ c(0.0179, # 17.9 ng/mL to mg/L
                         0, 0.14)
  )
)

## Model
mod <- rxode({
  ## Define covariate relationship
  ## E.g.:
  tv.CLp <- tv.CLp * (WGT/70)**0.838
  tv.CLm <- tv.CLm * (WGT/70)**0.56 * (CLCR/95)**0.487
  tv.Vcm <- tv.Vcm * (WGT/70)**0.83 - 2.25*(AGE-21)
  
  ## Define random effects
  ka <-  tv.ka * exp(eta.ka)
  CLp <-  tv.CLp * exp(eta.CLp) 
  Vcp <-  tv.Vcp * exp(eta.Vcp) 
  CLd <-  tv.CLd * exp(eta.CLd)
  Vp <-  tv.Vp * exp(eta.Vp)
  CLm <-  tv.CLm * exp(eta.CLm)
  Vcm <-  tv.Vcm * exp(eta.Vcm)
  fu <- tv.fu
  f  <- tv.f
  
  ## Define model
  
  d/dt(depot) <- -ka*depot
  f(depot) <- f
  d/dt(centr.OP) <- ka*depot - CLp/Vcp*centr.OP
    - CLd/Vcp*centr.OP + CLd/Vp*peri.OP

  d/dt(peri.OP) <- CLd/Vcp*centr.OP - CLd/Vp*peri.OP
  d/dt(centr.OC) <- CLp/Vcp*centr.OP - CLm/Vcm*centr.OC
  
  ## Define output
  C_centr <- centr.OC/Vcm * fu
  C_centr_wt_res <- C_centr * (1 + prop.sd) + add.sd 
})



