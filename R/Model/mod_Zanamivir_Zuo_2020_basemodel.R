## Meta data
mod_meta <- list(
  drug = "Zanamivir",
  is.prodrug = FALSE,
  n.cmt = 2, 
  is.covariate = FALSE, # unclear how some covariates are parameterized so we go for just the base model
  population = "Healthy adults and hospitalized adult and pediatric subjects with influenza", 
  route = "IV", 
  author = "Zuo",
  year = "2020", 
  DOI = "https://doi.org/10.1111/cts.12697",
  journal = "Clinical and Translational Science",
  description = "Developed using data from Healthy adults and hospitalized adult and pediatric subjects with influenza following intravenous administration. Two-compartment model with first-order elimination, and interindividual variability on CL and Vc. Covariate relationships could not be reliably extracted from the publication."
)

mod_settings <- list(
  prodrug = NA,
  cmt_dosing = "centr", 
  covariate = list(),
  type_output = "Total", 
  fu = 1 
)

mod_unit <- list(
  tv.CL = "L/h",
  tv.Vc = "L",
  tv.Q = "L/h",
  tv.Vp = "L",
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.CL = 4.12, # clearance (L/h)
    tv.Vc = 12.9, # volume of distribution central CMT (L)
    tv.Q = 2.59, # intercompartmental CL (L/h)
    tv.Vp = 4.32, # volume of distribution peripheral CMT (L)
    tv.fu = mod_settings$fu 
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.CL ~ 0.694^2,
    eta.Vc ~ 0.509^2,
    eta.Q ~ 0^2,
    eta.Vp ~ 0^2
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd + prop.sd ~ c(0.0268,
                         0, sqrt(0.272))
  )
)

## Model
mod <- rxode({
  ## Define covariate relationship
  ## Define random effects
  CL <- tv.CL * exp(eta.CL) 
  Vc <- tv.Vc * exp(eta.Vc)
  Q <- tv.Q * exp(eta.Q)
  Vp <- tv.Vp * exp(eta.Vp)
  fu <- tv.fu

  ## Define model
  d/dt(centr) <- -(CL+Q)/Vc*centr + Q/Vp*peri
  d/dt(peri) <- Q/Vc*centr - Q/Vp*peri
  
  ## Define output
  C_centr <- centr/Vc * fu 
  C_centr_wt_res <- C_centr * (1 + prop.sd) + add.sd 
})



