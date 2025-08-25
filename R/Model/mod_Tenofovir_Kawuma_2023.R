## Meta data
mod_meta <- list(
  drug = "Tenofovir",
  is.prodrug = TRUE, #if the model is built for prodrug or not 
  n.cmt = 2, # number of compartments
  is.covariate = FALSE, # FALSE = no covariate;
  population = "Adults with HIV", # patient population
  route = "Oral", # IV; Oral; 
  author = "Kawuma", # last name of the first author
  year = "2023", # year of publication
  DOI = "https://doi.org/10.1002/psp4.12955",
  journal = "CPT: Pharmacometrics & Systems Pharmacology", # write in full
  description = "Developed using data from adults with HIV following oral administration of two prodrugs of tenofovir (TDF and TAF). First-order absorption for TDF, parallel fast and slow absorption for TAF, and a two compartment disposition model for tenofovir with first-order elimination, incorporating body weight as covariate, and interindividual variability on CL, F_TDF, Ka_TDF and Ka_TAF."
)


mod_settings <- list(
  prodrug = c("Tenofovir alafenamide (TAF)", "Tenofovir disoproxil fumarate (TDF)"), # leave blank if absent
  cmt_dosing = c("depot.TAF", "depot.TDF"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  covariate = list(), # if mod_meta$is.covariate = FALSE
  # when mod_meta$is.covariate = TRUE, use the below code
  # covariate = list(
  #   name = c("WGT", "AGE", "eGFR", "SEX"),
  #   # normalization is the value that a covariate is normalized to
  #   # You should use the value reported in the publication
  #   # This is often the median or mean value of the patient population in their study
  #   normalization = c(70, 28, 100, "female"),
  #   unit = c("kg", "year", "ml/min/1.73m2", "Binary")
  # ),
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)

mod_unit <- list(
  tv.f.TAF = "",
  tv.f.TDF = "",
  tv.ka.TAF = "1/h",
  tv.ka.TDF = "1/h",
  tv.thalf.TAF.slow = "day",
  tv.frac.TAF.fast = "",
  tv.CL = "L/h",
  tv.Vc = "L",
  tv.Q1 = "L/h",
  tv.Vp1 = "L",
  tv.fu = ""
)


## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.f.TAF = 0.822, # bioavailability TAF
    tv.f.TDF = 1, # bioavailability TDF
    # tv.f = 1, # bioavailability in fraction, set as 1 if not reported or for IV
    # tv.ka = 1.8, # absorption rate constant (/h)
    tv.ka.TAF = 1.45, # absorption rate constant (/h)
    tv.ka.TDF = 3.04, # absorption rate constant (/h)
    tv.thalf.TAF.slow = 6.83, # in days; half life of slow transition of TAF to tenofovir
    tv.frac.TAF.fast = 0.324, # fast fraction of TAF entering systemic circulation immediately
    tv.CL = 44.7, # clearance (L/h)
    tv.Vc = 378, # volume of distribution of central compartment (L)
    tv.Q1 = 157, # inter-compartmental clearance between central and the 1st peripheral compartment (L/h)
    tv.Vp1 = 356, # volume of distribution of the 1st peripheral compartment (L)
    # tv.Q2 = 0, # inter-compartmental clearance between central and the 2nd peripheral compartment (L/h)
    # tv.Vp2 = 0, # volume of distribution of the 2nd peripheral compartment (L)
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.f.TDF ~ 0.239^2,
    eta.f.TAF ~ 0^2,
    # eta.f ~ 0^2,
    eta.ka.TAF ~ 0.663^2,
    eta.ka.TDF ~ 1.145^2,
    # eta.ka ~ 0^2,
    eta.CL ~ 0.201^2,
    eta.Vc ~ 0^2,
    # or omega blocks
    # eta.CL + eta.Vc ~ c(0^2,  
    #                     0^2, 0^2),
    eta.Q1 ~ 0^2,
    eta.Vp1 ~ 0^2
    # eta.Q2 ~ 0^2,
    # eta.Vp2 ~ 0^2
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd + prop.sd ~ c(0.0001,
                         0, 0.119)
  )
)

## Model
mod <- rxode({
  ## Define covariate relationship
  ## E.g.:
  # tv.CL <- tv.CL * 0.1*(Scr-140) * (WGT/70)**0.75
  # tv.Vc <- tv.Vc * (WGT/70)
  
  ## Define random effects
  f.TAF <- tv.f.TAF * exp(eta.f.TAF)
  f.TDF <- tv.f.TDF * exp(eta.f.TDF)
  ka.TAF <-  tv.ka.TAF * exp(eta.ka.TAF)
  ka.TDF <-  tv.ka.TDF * exp(eta.ka.TDF)
  frac.TAF.fast <- tv.frac.TAF.fast
  ke.TAF.slow <- 0.693/tv.thalf.TAF.slow 
  
  CL <-  tv.CL * exp(eta.CL) 
  Vc <-  tv.Vc * exp(eta.Vc) 
  Q1 <-  tv.Q1 * exp(eta.Q1)
  Vp1 <-  tv.Vp1 * exp(eta.Vp1)
  # Q2 <-  tv.Q2 * exp(eta.Q2)
  # Vp2 <-  tv.Vp2 * exp(eta.Vp2)
  fu <- tv.fu

  ## Define model
  d/dt(depot.TAF) <- -ka.TAF*depot.TAF
  f(depot.TAF) <- f.TAF
  d/dt(depot.TDF) <- -ka.TDF*depot.TDF
  f(depot.TDF) <- f.TDF
  
  d/dt(intracell) <- ka.TAF*depot.TAF*(1-frac.TAF.fast) - ke.TAF.slow*intracell
  d/dt(centr) <- ka.TAF*depot.TAF*frac.TAF.fast + ka.TDF*depot.TDF - CL/Vc*centr + 
    -Q1/Vc*centr + Q1/Vp1*peri1
  d/dt(peri1) <- -Q1/Vp1*peri1 + Q1/Vc*centr
    
  # d/dt(depot) <- -ka*depot
  # f(depot) <- f
  # d/dt(centr) <- ka*depot - CL/Vc*centr + 
  #   -Q1/Vc*centr + Q1/Vp1*peri1 +
  #   -Q2/Vc*centr + Q2/Vp2*peri2
  # d/dt(peri1) <- -Q1/Vp1*peri1 + Q1/Vc*centr
  # d/dt(peri2) <- -Q2/Vp2*peri1 + Q2/Vc*centr
  
  ## Define output
  C_centr <- centr/Vc * fu
  C_centr_wt_res <- C_centr * (1 + prop.sd) + add.sd 
})



