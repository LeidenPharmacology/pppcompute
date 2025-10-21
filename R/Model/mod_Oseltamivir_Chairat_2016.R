## Meta data
mod_meta <- list(
  drug = "Oseltamivir",
  is.prodrug = TRUE, #if the model is built for prodrug or not 
  n.cmt = 3, # number of compartments
  is.covariate = TRUE, # FALSE = no covariate;
  population = "Obese and non-obese adult volunteers", # patient population
  route = "Oral", # IV; Oral; 
  author = "Chairat", # last name of the first author
  year = "2016", # year of publication
  DOI = "https://doi.org/10.1111/bcp.12892",
  journal = "British Journal of Clinical Pharmacology", # write in full
  description = "Developed using data from obese and non-obese adult volunteers following oral administration. One-compartment models for the parent and the active metabolite, linked with a metabolism compartment, and first-order absorption and elimination, incorporating CrCl as covariate, and interindividual variability on F, Ka, CL_parent, V_parent, Km and V_metabolite."
)

mod_settings <- list(
  prodrug = c(), # leave blank if absent
  cmt_dosing = c("depot"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  covariate = list(
    name = c("CLCR"),
    normalization = c(73),
    unit = c()
  ), # if mod_meta$is.covariate = FALSE
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)
mod_unit <- list(
  tv.ka.OS = "1/h",
  tv.CL.OS = "L/h",
  tv.V.OS = "L",
  tv.CL.OC = "L/h",
  tv.V2.OC = "L"
)
## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.f.OS = 1, # bioavailability OS
    tv.ka.OS = 2.81, # absorption rate constant (/h)
    tv.CL.OS = 585, # OS non-metabolism CL (L/h)
    tv.V.OS = 1110, # volume of distribution of OS compartment (L)
    tv.km = 2.13,
    tv.CL.OC = 20.6, # OC CL (L/h)
    tv.V2.OC = 159, # volume of distribution of OC compartment (L)
    tv.CLCR = 0.384 ,
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.f.OS ~ 0.176^2,
    eta.ka.OS ~ 0.987^2,
    eta.CL.OS ~ 0.166^2,
    eta.V.OS ~ 0.186^2,
    eta.km   ~ 0.432^2,
    eta.V2.OC ~ 0.187^2
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd.os ~ c(0.431),#OS
    add.sd.oc ~ c(0.161)#OC
  )
)

## Model
mod <- rxode({
  ## Define covariate relationship
  #tv.V <- tv.V * (GFR/70)**tv.GFR
  
  ## Define random effects
  tv.f <-  tv.f.OS
  ka.OS<-  tv.ka.OS
  CL.OS<-  tv.CL.OS #* (1+tv.CLCR*(CLCR-73))
  V.OS <-  tv.V.OS
  #tv.km<-  tv.km
  CL.OC<-  tv.CL.OC
  V2.OC<-  tv.V2.OC
  
  f    <-  tv.f    * exp(eta.f.OS)
  ka   <-  ka.OS   * exp(eta.ka.OS)
  CL.os<-  CL.OS/f * exp(eta.CL.OS)
  V.os <-  V.OS/f  * exp(eta.V.OS)
  km   <-  tv.km   * exp(eta.km)
  CL.oc<-  CL.OC/f
  V.oc <-  V2.OC/f * exp(eta.V2.OC)
  fu <- tv.fu

  ## Define model
  d/dt(depot)    <- - ka * depot
  d/dt(centr.os) <-   ka * depot - centr.os*CL.os/V.os
  d/dt(m)        <-                centr.os*CL.os/V.os - km*m
  d/dt(centr.oc) <-                                      km*m - centr.oc*CL.oc/V.oc
    
  ## Define output
  dv.os ~ centr.os/V.os + add.sd.os
  dv.oc ~ centr.oc/V.oc + add.sd.oc
  
  # 0801: for C_centr
  C_centr <- centr.oc/V.oc
})



