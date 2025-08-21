## Meta data
mod_meta <- list(
  drug = "Molnupiravir",
  is.prodrug = TRUE, # beta-D-N4-hydroxycytidine (NHC) is active compound; prodrug is not modelled
  n.cmt = 2, # and 7.84 transit compartments
  is.covariate = TRUE, 
  population = "Healthy + COVID-19 (hospitalized and non-hospitalized)", 
  route = "Oral", # study included both 'capsule/suspension' and 'oral solution'
  author = "Bihorel",
  year = "2023", 
  DOI = "https://doi.org/10.1002/psp4.13031",
  journal = "CPT: Pharmacometrics & Systems Pharmacology" ,
  description = "Developed using data from adults with COVID-19 following oral administration. One‑compartment model with first-order elimination, incorporating dose, ventilation status and BSA as covariates, and interindividual variability on CL."
)

mod_settings <- list(
  prodrug = "Molnupiravir",
  cmt_dosing = "X1", 
  covariate = list(
    name = c("WGT", "BMI", "SEX", "FOOD", "FORMULATION", "POP"),
    normalization = c(80, 28, "Male", "Fasted", "Capsule/suspension", "Healthy"), # alternatives: SEX=1 --> Female; FOOD=1 --> High-fat meal; FORMULATION=1 --> Solution; POP=1 --> COVID19
    unit = c("kg", "kg/m2", "Binary", "Binary", "Binary")
  ),
  type_output = "Total", 
  fu = 1 
)

mod_unit <- list(
  tv.f = "", # fixed to 1 so all parameters are apparent
  tv.ka = "1/h",
  tv.MTT = "h",
  tv.NN = "", 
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
    tv.f = 1, # fixed to 1 so all parameters are apparent
    tv.ka = 0.797, # absorption rate (1/h)
    tv.MTT = 0.435, # mean absorption transit time (h)
    tv.NN = 7.84, # number of transit compartments 
    tv.CL = 70.6, # clearance (L/h) 
    tv.Vc = 63.9, # volume of distribution central cmt (L)
    tv.Q = 2.99, # inter-compartmental clearance (L/h)
    tv.Vp = 68.3, # volume of distribution peripheral cmt (L)
    tv.fu = mod_settings$fu 
  ),
  ## random-effect parameters (in variance)
  omega = lotri( 
    eta.f ~ 0^2,
    eta.ka ~ 0^2,
    eta.MTT ~ 0^2,
    eta.NN ~ 0^2,
    eta.CL ~ 0.434^2, 
    eta.Vc ~ 0.629^2,
    eta.Q ~ 0^2,
    eta.Vp ~ 0^2
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    prop.sd.1 ~ sqrt(0.0652), # for healthy subjects
    prop.sd.2 ~ sqrt(0.247) # for COVID19 subjects
  )
)

## Model
mod <- rxode({
  ## Define covariate relationships
  tv.CL <- tv.CL * (WGT/80)**0.412
  tv.Vc <- tv.Vc * (1-0.330*SEX) * (BMI/28)**0.997
  tv.MTT <- tv.MTT * (1+4.22*FOOD) * (1-0.616*FORMULATION)
    
  ## Define random effects
  f <- tv.f * exp(eta.f)
  ka <- tv.ka * exp(eta.ka)
  MTT <- tv.MTT * exp(eta.MTT)
  NN <- tv.NN * exp(eta.NN)
  CL <- tv.CL * exp(eta.CL)
  Vc <- tv.Vc * exp(eta.Vc)
  Q <- tv.Q * exp(eta.Q)
  Vp <- tv.Vp * exp(eta.Vp)
  fu <- tv.fu
  
  ## Define model
  ktr <- NN/MTT # transit rate constant
  
  d/dt(X1) <- -ktr*X1
  d/dt(X2) <- ktr*X1 - ktr*X2
  d/dt(X3) <- ktr*X2 - ktr*X3
  d/dt(X4) <- ktr*X3 - ktr*X4
  d/dt(X5) <- ktr*X4 - ktr*X5
  d/dt(X6) <- ktr*X5 - ktr*X6
  d/dt(X7) <- ktr*X6 - ktr*X7
  d/dt(X8) <- ktr*X7 - ka*X8 # rounded NN=7.84 to NN=8
  d/dt(centr) <- ka*X8 - (CL+Q)/Vc*centr + Q/Vp*peri
  d/dt(peri) <- Q/Vc*centr - Q/Vp*peri

  ## Define output
  C_centr <- centr/Vc*fu
  C_centr_wt_res <- C_centr + C_centr*((1-POP)*prop.sd.1 + POP*prop.sd.2)
})



