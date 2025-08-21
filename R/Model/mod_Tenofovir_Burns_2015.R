## Meta data
mod_meta <- list(
  drug = "Tenofovir",
  is.prodrug = TRUE, #if the model is built for prodrug or not 
  n.cmt = 2, # number of compartments
  is.covariate = TRUE, # FALSE = no covariate;
  population = "Healthy women", # patient population
  route = "Oral",
  author = "Burns", # last name of the first author
  year = "2015", # year of publication
  DOI = "https://doi.org/10.1093/jac/dky466",
  journal = "Journal of Antimicrobial Chemotherapy", # write in full
  description = "Developed using data from healthy women following oral administration. Two‑compartment model for the parent and one-compartment model for the active metabolite, with first-order absorption including lag time and first-order conversion and elimination, incorporating body weight as covariates, and interindividual variability on Ka, Vc_parent, CL_parent and conversion rate."
)

mod_settings <- list(
  prodrug = c(""), # leave blank if absent
  cmt_dosing = c("depot"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  # covariate = list(), # if mod_meta$is.covariate = FALSE
  # when mod_meta$is.covariate = TRUE, use the below code
  covariate = list(
    name = c("WGT"),
    # normalization is the value that a covariate is normalized to
    # You should use the value reported in the publication
    # This is often the median or mean value of the patient population in their study
    normalization = c(73),
    unit = c("kg")
  ),
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)

mod_unit <- list(
  tv.k23 = "1/h",
  tv.k32 = "1/h",
  tv.k20 = "1/h",
  tv.k24 = "1/h",
  tv.k40 = "1/h",
  tv.f = "",
  tv.Vc = "L",
  tv.ka = "1/h",
  tv.tlag = "h",
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.k23 = 0.631, # rate constant from central to peripheral (1/h)
    tv.k32 = 0.396, # rate constant from peripheral to central (1/h)
    tv.k20 = 0.13, # rate constant of central compartment (1/h)
    tv.k24 = 0.017, # rate constant from central to TFV-DP (1/h)
    tv.k40 = 0.013, # arte constant of TFV-DP compartment (1/h)
    tv.f = 0.98, # relative bioavailability
    tv.Vc = 385.71, # volume of distribution of central compartment (L)
    tv.ka = 9.79, # absorption rate constant (/h)
    tv.tlag = 0.5, # absorption lag
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    # eta.f ~ 0^2,
    eta.ka ~ 1.602^2,
    eta.Vc ~ 0.193^2,
    eta.k20 ~ 0.3622^2,
    eta.k24 ~ 1.5949^2
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    prop.sd.TFV ~ 0.2748,
    prop.sd.TFVDP ~ 0.3118
  )
)

## Model
mod <- rxode({
  ## Define covariate relationship
  tv.Vc <- tv.Vc - 2.16*(73-WGT)
  
  ## Define random effects
  k23 <- tv.k23
  k32 <- tv.k32
  k20 <- tv.k20 * exp(eta.k20)
  k24 <- tv.k24 * exp(eta.k24)
  k40 <- tv.k40
  ka <-  tv.ka * exp(eta.ka)
  Vc <-  tv.Vc * exp(eta.Vc)
  
  CL.TFV <- k20*Vc         # apparent clearance (L/h)
  Q <- k23*Vc              # inter-compartmental clearance between central and the Vp (L/h)
  Vp.TFV <- Q/k32          # volume of distribution of peripheral compartment (L)
  CLm <- k24*Vc            # TFV metabolism (L/h)
  Vp.TFVDP <- CLm/k24      # volume of distribution of TFV-DP compartment (L)
  CL.TFVDP <- k40*Vp.TFVDP # TFV-DP clearance (L/h)
  
  tlag <- tv.tlag
  fu <- tv.fu
  f  <- tv.f
  
  ## Define model
  
  d/dt(depot) <- -ka*depot
  f(depot) <- f
  alag(depot) <- tlag
  d/dt(centr) <- ka*depot - CL.TFV/Vc*centr +
    Q/Vp.TFV*peri - Q/Vc*centr -
    CLm/Vc*centr
  d/dt(peri) <- -Q/Vp.TFV*peri + Q/Vc*centr
  d/dt(intracell) <- CLm/Vc*centr - CL.TFVDP/Vp.TFVDP*intracell
  
  ## Define output
  C_centr <- centr/Vc * fu
  C_centr_wt_res <- C_centr * (1 + prop.sd.TFV)
  C_intracell <- intracell/Vp.TFVDP * fu
  C_intracell_wt_res <- C_intracell * (1 + prop.sd.TFVDP)
})



