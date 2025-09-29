# Meta data
mod_meta <- list(
  drug = "Abacavir",
  is.prodrug = F, #if the model is built for prodrug or not 
  n.cmt = 3, # number of compartments
  is.covariate = F, # FALSE = no covariate;
  population = "Pregnant women",
  route = "Oral", # IV; Oral; 
  author = "Fauchet", # last name of the first author
  year = "2014", # year of publication
  DOI = "https://doi.org/10.1128/aac.03469-14",
  journal = "Antimicrobial Agents and Chemotherapy", # write in full
  #To add a one-sentence description of the model. 
  description = "One-compartment pharmacokinetic model with first-order absorption and elimination, developed to analyze the population pharmacokinetics of abacavir in HIV-infected pregnant and nonpregnant women."
)

mod_unit <- list(
  tv.ka = "1/h",
  tv.CL = "L/h",
  tv.Vc = "L"
)

mod_settings <- list(
  cmt_dosing = "depot", # "centr" = IV; "depot" = Oral; 
  # covariates = FALSE, # FALSE = no covariate; 
  # if yes, use the code below
  # covariates = list(
  #   name = c("WGT", "AGE", "eGFR", "SEX"),
  #   unit = c("kg", "year", "ml/min/1.73m2", "Binary"),
  #   # normalization is the value that a covariate is normalized to 
  #   # This often the median or mean value of the population in the study
  #   normalization = c(70, 28, 100, "Female") 
  # ),
  covariates = list(
    name = c(),
    unit = c(),
    # normalization is the value that a covariate is normalized to 
    # This often the median or mean value of the population in the study
    normalization = c() 
  ),
  iov = FALSE # of TRUE to indicate if the original study included IOVs
)

# Model parameters
mod_params <- list(
  # fixed-effect parameters
  theta = c(
    # fixed-effect parameters
    tv.ka = 1.8, # absorption rate constant (/h)
    tv.CL = 41.3, # clearance (L/h)
    tv.Vc = 119 # volume of distribution of central compartment (L)
    # tv.Q1 = 0, # inter-compartmental clearance between central and the 1st peripheral compartment (L/h)
    # tv.Vp1 = 0, # volume of distribution of the 1st peripheral compartment (L)
    # tv.Q2 = 0, # inter-compartmental clearance between central and the 2nd peripheral compartment (L/h)
    # tv.Vp2 = 0 # volume of distribution of the 2nd peripheral compartment (L)
  ),
  # random-effect parameters (in variance)
  omega = lotri(
    eta.ka ~ 0^2,
    eta.CL + eta.Vc ~ c(0.167^2,  # omega blocks
                        0^2, 0^2)
    # eta.Q1 ~ 0^2,
    # eta.Vp1 ~ 0^2,
    # eta.Q2 ~ 0^2,
    # eta.Vp2 ~ 0^2
  ),
  # residuals (in standard deviation)
  sigma = lotri(
    add.sd + prop.sd ~ c(0,
                         0, 0.438)
  )
)

# Model
mod <- rxode({
  # Define covariate relationship
  # E.g.:
  # tv.CL <- tv.CL * Scr/140 * (WGT/70)**0.75
  # tv.Vc <- tv.Vc * (WGT/70)
  
  # Define random effects 
  ka <-  tv.ka * exp(eta.ka)
  CL <-  tv.CL * exp(eta.CL) 
  Vc <-  tv.Vc * exp(eta.Vc) 
  # Q1 <-  tv.Q1 * exp(eta.Q1)
  # Vp1 <-  tv.Vp1 * exp(eta.Vp1)
  # Q2 <-  tv.Q2 * exp(eta.Q2)
  # Vp2 <-  tv.Vp2 * exp(eta.Vp2)

  # Define model
  d/dt(depot) <- -ka*depot
  d/dt(centr) <- ka*depot - CL/Vc*centr 
  #   -Q1/Vc*centr + Q1/Vp1*peri1 -Q2/Vc*centr + Q2/Vp2*peri2
  # d/dt(peri1) <- -Q1/Vp1*peri1 + Q1/Vc*centr
  # d/dt(peri2) <- -Q2/Vp2*peri2 + Q2/Vc*centr

  # Define output
  C_centr <- centr/Vc
  Cp_wt_res <- C_centr * (1 + prop.sd) + add.sd 
})



