## Meta data
mod_meta <- list(
  drug = "Remdesivir",
  # is.prodrug = F, #if the model is built for prodrug or not 
  # n.cmt = 2, # number of compartments
  # # absorption
  # is.covariate = FALSE, # FALSE = no covariate;
  population = "COVID-19 patient", # patient population
  route = "IV", # IV; Oral; 
  author = "Leegwater", # last name of the first author
  year = "2022", # year of publication
  DOI = "https://journals.asm.org/doi/10.1128/aac.00254-22",
  journal = "Antimicrobial agents and chemotherapy" # write in full
)

mod_unit <- list(
  tv.CL.Rem = "L/h",
  tv.V.Rem = "L",
  tv.CL.GS = "L/h",
  tv.V2.GS = "L",
  tv.GFR = "",
  tv.fu = ""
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

## Model
mod <- rxode({
  ## Define random effects
  tv.CL <- tv.CL.Rem
  tv.V <- tv.V.Rem
  tv.CLm <- tv.CL.GS * ((GFR/94)**tv.GFR)
  tv.V2 <- tv.V2.GS
  
  CLtoM <- tv.CL * exp(eta.CL.Rem)
  CL <-  0.1 * CLtoM
  V <-  tv.V * exp(eta.V.Rem) 
  CLm <-  tv.CLm * exp(eta.CL.GS)
  V2 <-  tv.V2 * exp(eta.V2.GS)
  # Q2 <-  tv.Q2 * exp(eta.Q2)
  # Vp2 <-  tv.Vp2 * exp(eta.Vp2)
  fu <- tv.fu

  ## Define model
  d/dt(centr) <- - centr*CL/V - centr*CLtoM/V
  d/dt(peri1) <-                centr*CLtoM/V - peri1*CLm/V2

  ## Define output
  DV_REM ~ centr/V + add.sd.Rem
  DV_GS44 ~ peri1/V2 + add.sd.GS
  
  C_centr <- centr/V * fu
})



