## Meta data
mod_meta <- list(
  drug = "Remdesivir",
  is.prodrug = TRUE, #if the model is built for prodrug or not 
  n.cmt = 2, # number of compartments
  is.covariate = TRUE, # FALSE = no covariate;
  population = "Hospitalized COVID-19 patients", # patient population
  route = "IV", # IV; Oral; 
  author = "Leegwater", # last name of the first author
  year = "2022", # year of publication
  DOI = "https://doi.org/10.1128/aac.00254-22",
  journal = "Antimicrobial Agents and Chemotherapy", # write in full
  description = "Developed using data from hospitalized adults with COVID-19 following IV administration. One-compartment models for both the parent and the active metabolite (GS‐441524), with first-order conversion and elimination, incorporating eGFR as covariate, and interindividual variability on nonrenal CL_parent, V_parent, CL_metabolite and V_metabolite."
)

mod_settings <- list(
  prodrug = c(), # leave blank if absent
  cmt_dosing = c("centr"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  covariate = list(
    name = c("GFR"),
    normalization = c(94),
    unit = c("mL/min/1.73 m2")
  ), # if mod_meta$is.covariate = FALSE
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.CL.Rem = 207, # RDV non-metabolism CL (L/h)
    tv.V.Rem = 157, # volume of distribution of Rem compartment (L)
    tv.CL.GS = 27.6, # GS CL (L/h)
    tv.V2.GS = 1060, # volume of distribution of GS compartment (L)
    tv.GFR = 1.76 ,
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.CL.Rem ~ 0.151^2,
    eta.V.Rem ~ 0.229^2,
    eta.CL.GS ~ 0.225^2,
    eta.V2.GS ~ 0.184^2
    #eta.GFR ~ 0^2
  ),
  ## residuals (in standard deviation)
  sigma1 = lotri(
    add.sd.Rem ~ c(0.0294),#Rem
    add.sd.GS ~ c(0.014)#GS
  )
)
mod_unit <- list(
  tv.CL.Rem = "L/h",
  tv.V.Rem = "L",
  tv.CL.GS = "L/h",
  tv.V2.GS = "L"
)
## Model
mod <- rxode({
  ## Define random effects
  tv.CL <- tv.CL.Rem
  tv.V <- tv.V.Rem
  tv.CLm <- tv.CL.GS * ((GFR/94)**tv.GFR)
  tv.V2 <- tv.V2.GS
  
  CLtoM <- tv.CL * exp(eta.CL.Rem)
  CL <-  0.1 * CLtoM
  Vd <-  tv.V * exp(eta.V.Rem) 
  CLm <-  tv.CLm * exp(eta.CL.GS)
  V2 <-  tv.V2 * exp(eta.V2.GS)
  # Q2 <-  tv.Q2 * exp(eta.Q2)
  # Vp2 <-  tv.Vp2 * exp(eta.Vp2)
  fu <- tv.fu

  ## Define model
  d/dt(centr) <- - centr*CL/Vd - centr*CLtoM/Vd
  d/dt(peri1) <-                centr*CLtoM/Vd - peri1*CLm/V2

  ## Define output
  DV_REM ~ centr/Vd + add.sd.Rem
  DV_GS44 ~ peri1/V2 + add.sd.GS
  
  # 0801: for C_centr 
  C_centr <- centr/Vd * fu
})



