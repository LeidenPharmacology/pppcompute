## Meta data
mod_meta <- list(
  drug = "Ribavirin",
  is.prodrug = FALSE, #if the model is built for prodrug or not 
  n.cmt = 3, # number of compartments
  is.covariate = TRUE, # FALSE = no covariate;
  population = "Lung transplant recipients and healthy volunteers", # patient population
  route = c("IV and oral"), # IV as loading dose + oral as maintenance dose 
  author = "Milliken", # last name of the first author
  year = "2019", # year of publication
  DOI = "https://doi.org/10.1093/jac/dky466",
  journal = "Journal of Antimicrobial Chemotherapy", # write in full
  description = "Developed using data from lung transplant recipients and healthy volunteers following combined IV and oral administration. Three-compartment model with first-order absorption and elimination, incorporating CrCl and being a lung transplant recipient as covariates, and interindividual variability on Ka, CL, Vc and both distribution clearances."
)

mod_settings <- list(
  prodrug = c(""), # leave blank if absent
  cmt_dosing = c("centr", "depot"), # "depot" = Oral; "centr" = IV; The order should match with the prodrug names
  # covariate = list(), # if mod_meta$is.covariate = FALSE
  # when mod_meta$is.covariate = TRUE, use the below code
  covariate = list(
    name = c("Pt", "CLCR"), # Pt - Patient type (0 = healthy control, 1 = lung transplant recipient)
    # normalization is the value that a covariate is normalized to
    # You should use the value reported in the publication
    # This is often the median or mean value of the patient population in their study
    normalization = c(0, 120),
    unit = c("", "ml/min/1.73m2")
  ),
  type_output = "Total", # "Total" or "Free" concentration of model output 
  fu = 1 # fraction of free concentration; fu = 1 - fraction of protein binding
)

mod_unit <- list(
  tv.f = "",
  tv.ka = "1/h",
  tv.CL = "L/h",
  tv.Vc = "L",
  tv.Vp1 = "L",
  tv.Vp2 = "L",
  tv.CLd1 = "L/h",
  tv.CLd2 = "L/h",
  tv.fu = ""
)

## Model parameters
mod_params <- list(
  ## fixed-effect parameters
  theta = c(
    tv.f = 0.512, # bioavailability
    tv.ka = 0.318, # absorption rate constant (/h)
    tv.CL = 17.5, # clearance (L/h)
    tv.Vc = 52.2, # volume of distribution of central compartment (L)
    tv.Vp1 = 152, # volume of distribution of 1st peripheral compartment (L)
    tv.Vp2 = 1140, # volume of distribution of 2nd peripheral compartment (L)
    tv.CLd1 = 40.7, # inter-compartmental clearance between central and 1st peripheral compartment (L/h)
    tv.CLd2 = 39.8, # inter-compartmental clearance between central and 2st peripheral compartment (L/h)
    tv.fu = mod_settings$fu # don't touch here
  ),
  ## random-effect parameters (in variance)
  omega = lotri(
    # eta.f ~ 0^2,
    eta.ka ~ 0.197^2,
    eta.Vc ~ 0.341^2,
    eta.CL ~ 0.349^2,
    eta.CLd1 ~ 0.346^2,
    eta.CLd2 ~ 0.494^2,
    eta.f ~ 0.448^2
    # # or omega blocks
    # eta.CLp + eta.CLm ~ c(0.201^2,
    #                       0.0987, 0.383^2),
    # eta.Vp + eta.Vcm ~ c(0.637^2,
    #                       0.218, 0.653^2)
  ),
  ## residuals (in standard deviation)
  sigma = lotri(
    add.sd + prop.sd ~ c(0,
                         0, 0.257)
  )
)

## Model
mod <- rxode({
  ## Define covariate relationship
  tv.CL <- tv.CL * (CLCR/120)**0.574 * 0.586**Pt
  
  ## Define random effects
  f <- tv.f * exp(eta.f)
  ka <-  tv.ka * exp(eta.ka)
  CL <-  tv.CL * exp(eta.CL) 
  Vc <-  tv.Vc * exp(eta.Vc)
  Vp1 <- tv.Vp1
  Vp2 <- tv.Vp2
  CLd1 <- tv.CLd1 * exp(eta.CLd1)
  CLd2 <- tv.CLd2 * exp(eta.CLd2)
  fu <- tv.fu
  
  ## Define model
  
  d/dt(depot) <- -ka*depot
  f(depot) <- f
  d/dt(centr) <- ka*depot - CL/Vc*centr +
    CLd1/Vp1*peri1 - CLd1/Vc*centr +
    CLd2/Vp2*peri2 - CLd2/Vc*centr
  d/dt(peri1) <- - CLd1/Vp1*peri1 + CLd1/Vc*centr
  d/dt(peri2) <- - CLd2/Vp2*peri2 + CLd2/Vc*centr
  
  ## Define output
  C_centr <- centr/Vc * fu
  C_centr_wt_res <- C_centr * (1 + prop.sd) + add.sd
})



