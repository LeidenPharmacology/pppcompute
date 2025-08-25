## Meta data
mod_meta <- list(
  drug = "Oseltamivir",
  is.prodrug = TRUE, # oseltamivir carboxylate (OC) is major metabolite and active compound, also modelled
  n.cmt = 3, # including depot (gut) cmt 
  is.covariate = TRUE, 
  population = "Pregnant and non-pregnant women", 
  route = "Oral", 
  author = "Pillai",
  year = "2015", 
  DOI = "https://doi.org/10.1111/bcp.12691",
  journal = "British Journal of Clinical Pharmacology" , # write in full
  description = "Developed using data from healthy subjects following oral or IV administration. Two-compartment model for the parent and three-compartment model for the active metabolite, linked with a metabolism compartment, and a first-pass metabolism compartment, with first-order absorption, conversion and elimination, incorporating probenecid co-administration as covariate, and interindividual variability on Ka, metabolic clearance of the parent, conversion rate and metabolite clearance."
)

mod_settings <- list(
  prodrug = "Oseltamivir",
  cmt_dosing = "depot", 
  covariate = list(
    name = "PREGNANCY",
    normalization = "Non-pregnant", # alternatives: PREGNANCY=1 --> Pregnant
    unit = "Binary"
  ),
  type_output = "Total", 
  fu = 1 
)

mod_unit <- list(
  tv.f = "",
  tv.ka = "1/h",
  tv.CL.p = "L/h",
  tv.fm = "" ,
  tv.CL.m = "L/h",
  tv.V.p = "L",
  tv.V.m = "L",
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.f = 1, # fixed to 1 so all parameters are apparent
    tv.ka = 0.6, # absorption rate 
    tv.CL.p = 532, # clearance prodrug (L/h)
    tv.fm = 0.945 * 284.36 / 312.4, # the fraction of OS metabolized to OC was fixed to 0.945, here I assume authors considered mass balance between parent and metabolite 
    tv.CL.m = 20, # clearance of metabolite (L/h)
    tv.V.p = 289, # volume of distribution prodrug (L)
    tv.V.m = 152, # apparent distribution volume of metabolite (L)
    tv.fu = mod_settings$fu 
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    eta.f ~ 0^2,
    eta.ka ~ 0.381^2,
    eta.CL.p ~ 0.392^2,
    eta.fm ~ 0^2,
    eta.CL.m ~ 0.308^2,
    eta.V.p ~ 0.927^2,
    eta.V.m ~ 0.359^2
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    prop.sd.p ~ 0.503, 
    add.sd.p ~ 1.5/1000, # as ng/mL in paper
    prop.sd.m ~ 0.15, 
    add.sd.m ~ 35.7/1000 # as ng/mL in paper
  )
)

## Model
mod <- rxode({
  ## Define covariate relationship
  tv.CL.m <- tv.CL.m + PREGNANCY * 8.1
  tv.V.m <- tv.V.m + PREGNANCY * 56
  
  ## Define random effects
  f <- tv.f * exp(eta.f)
  ka <- tv.ka * exp(eta.ka)
  CL.p <- tv.CL.p * exp(eta.CL.p) 
  fm <- tv.fm * exp(eta.fm) 
  CL.m <- tv.CL.m * exp(eta.CL.m)
  V.p <- tv.V.p * exp(eta.V.p)
  V.m <- tv.V.m * exp(eta.V.m)
  fu <- tv.fu

  ## Define model
  d/dt(depot) <- -ka*depot
  d/dt(centr.p) <- ka*depot - CL.p/V.p*centr.p 
  d/dt(centr.m) <- (CL.p*fm)/V.p*centr.p - CL.m/V.m*centr.m 

  ## Define output
  C_centr.p <- centr.p/V.p * fu # this is the prodrug
  C_centr.p_wt_res <- C_centr.p * (1 + prop.sd.p) + add.sd.p 
  C_centr.m <- centr.m/V.m * fu # this is the active metabolite
  C_centr.m_wt_res <- C_centr.m * (1 + prop.sd.m) + add.sd.m 
  
  # 0801: for C_centr
  C_centr <- centr.m/V.m * fu
})



