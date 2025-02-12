# Meta data
drug <- "Abacavir"
population <- "Pregnant women"
route <- "oral" #  
author <- "Fauchet"
year <- "2014"
DOI <- "https://doi.org/10.1128/aac.03469-14"
journal <- "Antimicrobial Agents and Chemotherapy"

# model settings
cmt_dosing <- "depot" # IV = "centr"; Oral = "depot"; 

mod <- function() {
  
  ini({
    # fixed-effect parameters
    tv.ka <- 1.8
    
    tv.CL <- 41.3
    tv.Vc <- 119
    
    tv.Q1 <- 0
    tv.Vp1 <- 0
    tv.Q2 <- 0
    tv.Vp2 <- 0
    
    # random-effect parameters (expressed in variance)
    eta.ka ~ 0^2
    eta.CL ~ 0.167^2
    eta.Vc ~ 0^2
    eta.Q1 ~ 0^2
    eta.Vp1 ~ 0^2
    eta.Q2 ~ 0^2
    eta.Vp2 ~ 0^2
    
    iov.ka ~ 0^2
    iov.CL ~ 0.2^2
    iov.Vc ~ 0^2
    iov.Q1 ~ 0^2
    iov.Vp1 ~ 0^2
    iov.Q2 ~ 0^2
    iov.Vp2 ~ 0^2
    
    # residuals (in standard deviation)
    add.sd ~ 0
    prop.sd ~ 0.438
    
  })
  
  model({
    ka <-  tv.ka * exp(eta.ka + iov.ka) 
    CL <-  tv.CL * exp(eta.CL + iov.CL) 
    Vc <-  tv.Vc * exp(eta.Vc + iov.Vc) 
    Q1 <-  tv.Q1 * exp(eta.Q1 + iov.Q1) 
    Vp1 <-  tv.Vp1 * exp(eta.Vp1 + iov.Vp1) 
    Q2 <-  tv.Q2 * exp(eta.Q2 + iov.Q2) 
    Vp2 <-  tv.Vp2 * exp(eta.Vp2 + iov.Vp2) 
    
    C_centr <- centr/Vc
    C_peri1 <- peri1/Vp1
    C_peri2 <- peri2/Vp2
    
    d/dt(depot) <- -ka*depot
    d/dt(centr) <- ka*depot - CL*C_centr + 
      -Q1*C_centr + Q1*C_peri1 + 
      -Q2*C_centr + Q2*C_peri2
    d/dt(peri1) <- -Q1*C_peri1 + Q1*C_centr
    d/dt(peri2) <- -Q2*C_peri1 + Q2*C_centr
    
    Cp <- C_centr * (1 + prop.sd) + add.sd 
  })
}


