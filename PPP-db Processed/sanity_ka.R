################
# This script is to check whether the ka is feasible.
################
f <- function(x, a, t) {
  (x-a)*t-log(x/a)
}

i <- 11
drug1 <- kaDF[i,]
ke <- kaDF[i,]$clearance/kaDF[i,]$volume_of_distribution

avalue <- ke
tvalue <- kaDF[i,]$tmax
sol1 <- uniroot(f, lower = 1e-300, upper = ke-1e-5, a = avalue, t = tvalue)$root
sol2 <- uniroot(f, lower = ke-1e-5, upper = 1e5, a = avalue, t = tvalue)$root

tmaxEst <- function(sol1, drug1){
  ode <- "    Vc <- tv.Vc
    C_centr <- centr/Vc * fu # free drug concentration
    CL <-  tv.CL ## This is coded as a variable in the model
    ke <- CL/Vc
    effDrug <- C_centr/(EC50+C_centr)
    
    d/dt(depot) <- -Ka*depot
    d/dt(centr) <- Ka*depot*FBio - ke*centr
    d/dt(auc)   <- C_centr #adding AUC into the rxode
    auc(0) <- 0"
  Params <- c(
    
    tv.CL = drug1$clearance,         # L/d: PMCID: PMC8308800  PMID: 34358081
    tv.Vc = drug1$volume_of_distribution,            # L: PMCID: PMC8308800  PMID: 34358081
    fu = 1,     
    FBio = 1,
    Ka = sol1,
    EC50 = 3,
    hill  = 1
  )
  IC <- c(0,0,0)
  model <- rxode2(model = ode)
  ev <- eventTable(amount.units = "mg", time.units = "hours")
  ev$add.dosing(dose = 100, nbr.doses = 1, dosing.to = "depot")   # dose goes into depot (gut)
  ev$add.sampling(seq(0, 30, by = 0.25))                          # quarter-hourly samples to 48h
  
  # 3) solve using the default ini parameter values
  out <- rxSolve(model, Params, ev, IC)
  
  result <- out[out$C_centr == max(out$C_centr),]
  return(result$time)
}

ode <- "    Vc <- tv.Vc
    C_centr <- centr/Vc * fu # free drug concentration
    CL <-  tv.CL ## This is coded as a variable in the model
    ke <- CL/Vc
    effDrug <- C_centr/(EC50+C_centr)
    
    d/dt(depot) <- -Ka*depot
    d/dt(centr) <- Ka*depot*FBio - ke*centr
    d/dt(auc)   <- C_centr #adding AUC into the rxode
    auc(0) <- 0"
Params <- c(

  tv.CL = drug1$clearance,         # L/d: PMCID: PMC8308800  PMID: 34358081
  tv.Vc = drug1$volume_of_distribution,            # L: PMCID: PMC8308800  PMID: 34358081
  fu = 1,     
  FBio = 1,
  Ka = sol1,
  EC50 = 3,
  hill  = 1
)
IC <- c(0,0,0)
model <- rxode2(model = ode)
ev <- eventTable(amount.units = "mg", time.units = "hours")
ev$add.dosing(dose = 100, nbr.doses = 1, dosing.to = "depot")   # dose goes into depot (gut)
ev$add.sampling(seq(0, 30, by = 0.25))                          # quarter-hourly samples to 48h

# 3) solve using the default ini parameter values
out <- rxSolve(model, Params, ev, IC)

Params2 <- c(
  
  tv.CL = drug1$clearance,         # L/d: PMCID: PMC8308800  PMID: 34358081
  tv.Vc = drug1$volume_of_distribution,            # L: PMCID: PMC8308800  PMID: 34358081
  fu = 1,     
  FBio = 1,
  Ka = sol2,
  EC50 = 3,
  hill  = 1
)
IC <- c(0,0,0)
model <- rxode2(model = ode)
ev <- eventTable(amount.units = "mg", time.units = "hours")
ev$add.dosing(dose = 100, nbr.doses = 1, dosing.to = "depot")   # dose goes into depot (gut)
ev$add.sampling(seq(0, 10, by = 0.25))                          # quarter-hourly samples to 48h

# 3) solve using the default ini parameter values
out2 <- rxSolve(model, Params2, ev, IC)


# 4) quick plot
plot(out2$time, (out2$C_centr), type = "l", xlab = "Time", ylab = "Plasma conc (mg/L)",col = "blue",
     main = "1-compartment oral model") #solution 2: 19.56321
lines(out$time, out$C_centr, type = "l", col = "red") #solution 1: 0.8065674
abline(v = kaDF[i,]$tmax, lwd = 2, lty = 2) # tmax: 0.17 hours
