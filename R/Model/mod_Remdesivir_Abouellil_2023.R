# Problems
# 1. type_output unknown, total/free conc was not specified in the paper
# 2. Cannot find omega and sigma



## Meta data
mod_meta <- list(
  drug = "Remdesivir",
  is.prodrug = TRUE,
  n.cmt = 6, # number of compartments of active metabolite
  is.covariate = FALSE, # FALSE = no covariate;
  population = "Healthy volunteers", # patient population
  route = "IV", # IV; Oral; 
  author = "Abouellil", # last name of the first author
  year = "2023", # year of publication
  DOI = "https://doi.org/10.1007/s00210-022-02292-6",
  journal = "Naunyn-Schmiedeberg's Archives of Pharmacology", # write in full
  description = "Developed using mean data from healthy adults following IV administration. Two-compartment models for the parent and two active metabolites (GS‐441524 and GS‐704277), with first-order conversion and elimination rates, and no covariates or interindividual variability."
)

mod_settings <- list(
  prodrug = c("Remdesivir (RDV)"), # leave blank if absent
  cmt_dosing = c("centr.RDV"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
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
  tv.f = "",
  tv.CL.RDV = "L/h",
  tv.Vc.RDV = "L",
  tv.Q1.RDV = "L/h",
  tv.Vp1.RDV = "L",
  
  # GS-774277
  tv.CL.GS7 = "L/h",
  tv.CLmc.GS7 = "L/h",
  tv.CLmp.GS7 = "L/h",
  tv.Vc.GS7 = "L",
  tv.Q1.GS7 = "L/h",
  tv.Vp1.GS7 = "L",
  
  # GS-441524
  tv.CL.GS4 = "L/h",
  tv.CLmc.GS4 = "L/h",
  tv.Vc.GS4 = "L",
  tv.Q1.GS4 = "L/h",
  tv.Vp1.GS4 = "L",
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    # RDV
    tv.f = 1, # bioavailability in fraction, set as 1 if not reported or for IV
    tv.CL.RDV = 18.1, # total body clearance of RDV (L/h)
    tv.Vc.RDV = 4.89, # volume of distribution of central compartment (L)
    tv.Q1.RDV = 13.2, # inter-compartmental clearance between central and the 1st peripheral compartment (L/h)
    tv.Vp1.RDV = 46.5, # volume of distribution of the 1st peripheral compartment (L)
    
    # GS-774277
    tv.CL.GS7 = 36.9, # total body clearance of GS-774277 (L/h)
    tv.CLmc.GS7 = 16.9, # central formation clearance of GS-774277 (L/h)
    tv.CLmp.GS7 = 18.9, # peripheral formation clearance of GS-774277 (L/h)
    tv.Vc.GS7 = 96.4, # volume of distribution of central compartment (L)
    tv.Q1.GS7 = 0.12, # inter-compartmental clearance between central and the 1st peripheral compartment (L/h)
    tv.Vp1.GS7 = 8.64, # volume of distribution of the 1st peripheral compartment (L)
    
    # GS-441524
    tv.CL.GS4 = 4.74, # total body clearance of GS-441524 (L/h)
    tv.CLmc.GS4 = 50.5, # central formation clearance of GS-441524 (L/h)
    tv.Vc.GS4 = 26.2, # volume of distribution of central compartment (L)
    tv.Q1.GS4 = 55, # inter-compartmental clearance between central and the 1st peripheral compartment (L/h)
    tv.Vp1.GS4 = 66.2, # volume of distribution of the 1st peripheral compartment (L)
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.CL.RDV ~ 0^2,
    eta.CLmc.GS7 ~ 0^2,
    eta.CLmp.GS7 ~ 0^2,
    eta.CL.GS7 ~ 0^2,
    eta.CLmc.GS4 ~ 0^2,
    eta.Vc.GS4 ~ 0^2,
    eta.Vp1.GS4 ~ 0^2
    # or omega blocks
    # eta.CL + eta.Vc ~ c(0^2,  
    #                     0^2, 0^2),
    # eta.Q1 ~ 0^2,
    # eta.Vp1 ~ 0^2
    # eta.Q2 ~ 0^2,
    # eta.Vp2 ~ 0^2
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd + prop.sd ~ c(0,
                         0, 0)
  )
)

## Model
mod <- rxode({
  ## Define covariate relationship
  ## E.g.:
  # tv.CL <- tv.CL * 0.1*(Scr-140) * (WGT/70)**0.75
  # tv.Vc <- tv.Vc * (WGT/70)
  
  ## Define random effects
  # RDV
  CL.RDV <- tv.CL.RDV
  Vc.RDV <- tv.Vc.RDV
  Q1.RDV <- tv.Q1.RDV
  Vp1.RDV <- tv.Vp1.RDV
  
  # GS-774277
  CL.GS7 <- tv.CL.GS7
  CLmc.GS7 <- tv.CLmc.GS7
  CLmp.GS7 <- tv.CLmp.GS7
  Vc.GS7 <- tv.Vc.GS7
  Q1.GS7 <- tv.Q1.GS7
  Vp1.GS7 <- tv.Vp1.GS7
  
  # GS-441524
  CL.GS4 <- tv.CL.GS4
  CLmc.GS4 <- tv.CLmc.GS4
  Vc.GS4 <- tv.Vc.GS4
  Q1.GS4 <- tv.Q1.GS4
  Vp1.GS4 <- tv.Vp1.GS4
  
  fu <- tv.fu

  ## Define model
  
  d/dt(centr.RDV) <- - CL.RDV/Vc.RDV*centr.RDV - 
    CLmc.GS7/Vc.RDV*centr.RDV -
    Q1.RDV/Vc.RDV*centr.RDV + Q1.RDV/Vp1.RDV*peri.RDV
  d/dt(peri.RDV) <- Q1.RDV/Vc.RDV*centr.RDV - Q1.RDV/Vp1.RDV*peri.RDV -
    CLmp.GS7/Vp1.RDV*peri.RDV
  d/dt(centr.GS7) <- - CL.GS7/Vc.GS7*centr.GS7 - 
    CLmc.GS4/Vc.GS7*centr.GS7 + CLmc.GS7/Vc.RDV*centr.RDV +
    Q1.GS7/Vp1.GS7*peri.GS7 - Q1.GS7/Vc.GS7*centr.GS7
  d/dt(peri.GS7) <- CLmp.GS7/Vp1.RDV*peri.RDV -
    Q1.GS7/Vp1.GS7*peri.GS7 + Q1.GS7/Vc.GS7*centr.GS7
  d/dt(centr.GS4) <- - CL.GS4/Vc.GS4*centr.GS4 +
    CLmc.GS4/Vc.GS7*centr.GS7 -
    Q1.GS4/Vc.GS4*centr.GS4 + Q1.GS4/Vp1.GS4*peri.GS4
  d/dt(peri.GS4) <- Q1.GS4/Vc.GS4*centr.GS4 - Q1.GS4/Vp1.GS4*peri.GS4
  
  ## Define output
  C_centr <- centr.GS4/Vc.GS4 * fu
  C_centr_wt_res <- C_centr * (1 + prop.sd) + add.sd 
})



