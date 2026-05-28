# RxODE module
# This script contains the separate function for the passing PKPD parameter
# Only one compartment model for demo
#
# Author: Qinhao Wu
set.seed(32)
rxode2::rxSetSeed(32)


#' Simulate a reference pharmacokinetic model from PopPK library
#'
#' Simulates a reference pharmacokinetic (PK) model defined externally
#' using an `rxode2` model specification. The simulation supports IV or
#' oral dosing, inter‑individual variability, covariate effects, and
#' calculation of exposure (AUC).
#'
#' @param dose A list defining the dosing regimen. Expected elements include:
#'   \itemize{
#'     \item `ld`: Loading dose amount.
#'     \item `md`: Maintenance dose amount.
#'     \item `inf1`: Infusion duration (minutes).
#'     \item `Delay1`: Time to first dose (days).
#'     \item `ii1`: Dosing interval (hours).
#'     \item `nbr1`: Number of doses.
#'     \item `D1`: Total treatment duration (days).
#'   }
#' @param mod_meta A list containing model metadata (included for interface
#'   consistency; not directly modified in this function).
#' @param mod_settings A list defining covariate information and
#'   normalization constants to be applied during simulation.
#' @param mod_unit A list defining model units (not directly used).
#' @param mod_params A list containing model parameters. Must include:
#'   \itemize{
#'     \item `theta`: Fixed‑effect parameter vector.
#'     \item `omega`: Variance–covariance matrix for inter‑individual variability.
#'     \item `sigma`: Residual error specification.
#'   }
#' @param mod Character string defining the base PK model written in
#'   `rxode2` syntax.
#' @param ar Character. Administration route, either `"IV"` or `"oral"`
#'   (default: `"IV"`).
#'
#' @details
#' This function performs the following steps:
#' \enumerate{
#'   \item Constructs an `rxode2` event table with loading and maintenance doses.
#'   \item Appends an AUC state equation to the supplied PK model.
#'   \item Applies inter‑individual variability and covariate effects.
#'   \item Simulates individual PK trajectories using `rxSolve()`.
#' }
#'
#' The AUC is calculated by integrating the central compartment
#' concentration (`C_centr`) over time:
#' \deqn{
#' \frac{d}{dt}(\mathrm{AUC}) = C_\mathrm{centr}
#' }
#'
#' Simulation time is expressed in hours, with output sampled every
#' 0.1 hours.
#'
#' @return
#' An `rxSolve` simulation object containing individual‑level PK
#' trajectories and exposure (AUC) for all simulated subjects.
#'
#' @examples
#' \dontrun{
#' sim <- simulateReferenceModel(
#'   dose = dose_regimen,
#'   mod_meta = meta,
#'   mod_settings = settings,
#'   mod_unit = units,
#'   mod_params = params,
#'   mod = oneCompartment
#' )
#' }
#'
#' @import rxode2
#' @importFrom dplyr %>%
#' @export
simulateReferenceModel <- function(dose, mod_meta, mod_settings, mod_unit, mod_params, mod, ar = "IV"){

  inf_time_ld <- dose$inf1/60.0   # loading dose infusion time in hours, 1/60 hour = 1 minute
  inf_time_md <- dose$inf1/60.0   # maintenance dose infusion time in hours, 1/60 hour = 1 minute
  rate_ld <- dose$ld / inf_time_ld
  rate_md <- dose$md / inf_time_md
  
  ev <- eventTable()
  if(ar=="IV"){
    ev$add.dosing(dose = dose$ld,start.time = dose$Delay1*24,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = 2, rate = rate_ld)# loading dose
  }else{
    ev$add.dosing(dose = dose$ld,start.time = dose$Delay1*24,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = 1, rate = rate_ld)# loading dose
  }
  if(dose$nbr1 > 1){
    if(ar=="IV"){
      ev$add.dosing(dose = dose$md,start.time = dose$Delay1*24+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = 2, rate = rate_md)
    }else{
      ev$add.dosing(dose = dose$md,start.time = dose$Delay1*24+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = 1, rate = rate_md)
    }
  }
  ev$add.sampling(seq(0,(dose$D1)*24, 0.1))
  ev <- ev%>%et(id=1:100)
  
  # Temporarily suppress error messages
  # sink(tempfile())  # Redirect output to a temporary file
  # try({
  # print(mod)
  mod <- rxode2(model = paste(mod, "\n d/dt(auc) <- C_centr \n auc(0) <- 0 # Initial condition for AUC" ))
  # }, silent = TRUE)
  # sink()
  inits <- rep(0,length(mod$state))
  
  cov <- c()
  for(i in 1:length(mod_settings$covariate$name)){
    cov[mod_settings$covariate$name[i]] <- as.numeric(mod_settings$covariate$normalization[i])
  }

  sim_p  <- rxSolve(mod, events = ev, 
                    params = c(mod_params$theta, cov),
                    inits = inits, omega = mod_params$omega, sigma = mod_params$sigma)
  
  return(sim_p)
}


#' Simulate a one‑compartment PK model with AUC calculation
#'
#' Simulates a population pharmacokinetic profile using a one‑compartment
#' model with first‑order absorption and elimination, free‑drug
#' concentration calculation, and exposure (AUC) tracking.
#'
#' @param dose A list defining the dosing regimen. Expected elements include:
#'   \itemize{
#'     \item `ld`: Loading dose amount.
#'     \item `md`: Maintenance dose amount.
#'     \item `inf1`: Infusion duration (minutes).
#'     \item `Delay1`: Time to first dose (days).
#'     \item `ii1`: Dosing interval (hours).
#'     \item `nbr1`: Number of doses.
#'     \item `D1`: Total treatment duration (days).
#'   }
#' @param vd Numeric. Apparent central volume of distribution (Vc).
#' @param cl Numeric. Apparent clearance (CL).
#' @param fu Numeric. Fraction unbound in plasma (default: 1).
#' @param FBio Numeric. Bioavailability fraction (default: 1).
#' @param ka Numeric. First‑order absorption rate constant (default: 1).
#' @param ec50 Numeric. Concentration producing 50\% of the maximal
#'   pharmacodynamic effect (used here only for exposure‑effect calculation).
#' @param omegaList Numeric vector of length 2 specifying inter‑individual
#'   variance for `Vc` and `CL` (default: `c(0.2^2, 0.2^2)`).
#' @param ar Character. Administration route, either `"IV"` or `"oral"`
#'   (default: `"IV"`).
#'
#' @details
#' This function defines an `rxode2` model with:
#' \itemize{
#'   \item A depot compartment with first‑order absorption.
#'   \item A central compartment with first‑order elimination.
#'   \item Free‑drug concentration calculation using `fu`.
#'   \item An auxiliary state variable integrating AUC over time.
#' }
#'
#' For IV dosing, drug is administered directly to the central compartment;
#' for oral dosing, drug is administered to the depot compartment.
#'
#' Inter‑individual variability is applied to clearance and volume using
#' log‑normal random effects.
#'
#' Simulation time is in hours, with output sampled every 0.1 hours.
#'
#' @return
#' An `rxSolve` simulation object containing individual‑level PK
#' concentration–time profiles and AUC values.
#'
#' @examples
#' \dontrun{
#' sim <- simulateCoreOneCompartment(
#'   dose = dose_regimen,
#'   vd = 50,
#'   cl = 5,
#'   ec50 = 0.5
#' )
#' }
#'
#' @import rxode2
#' @importFrom dplyr %>%
#' @export
simulateCoreOneCompartment <- function(dose, vd, cl,fu=1, FBio = 1, ka = 1, ec50, omegaList = c(0.2^2, 0.2^2), ar = "IV"){
  mod <- RxODE({
    Vc <- tv.Vc*exp(eta.Vc)
    C_centr <- centr/Vc * fu # free drug concentration
    CL <-  tv.CL*exp(eta.CL) ## This is coded as a variable in the model
    ke <- CL/Vc
    effDrug <- C_centr/(EC50+C_centr)
    
    d/dt(depot) <- -Ka*depot
    d/dt(centr) <- Ka*depot*FBio - ke*centr
    # d/dt(eff)   <- Kin - Kout*(1-effDrug)*eff
    d/dt(auc)   <- C_centr #adding AUC into the rxode
    auc(0) <- 0
    # eff(0) <- 0
    
  })
  
  t05 <- log(2)*vd/cl
  
  inf_time_ld <- dose$inf1/60.0   # loading dose infusion time in hours, 1/60 hour = 1 minute (this is only for the IV bolus)
  inf_time_md <- dose$inf1/60.0   # maintenance dose infusion time in hours, 1/60 hour = 1 minute (this is only for the IV bolus)

  rate_ld <- dose$ld / inf_time_ld
  rate_md <- dose$md / inf_time_md
  
  ev <- eventTable()
  if(ar=="IV"){
    ev$add.dosing(dose = dose$ld,start.time = dose$Delay1*24,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = "centr", rate = rate_ld)# loading dose
  }else{
    ev$add.dosing(dose = dose$ld,start.time = dose$Delay1*24,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = "depot", rate = rate_ld)# loading dose
  }
  if(dose$nbr1 > 1){
    if(ar=="IV"){
      ev$add.dosing(dose = dose$md,start.time = dose$Delay1*24+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = "centr", rate = rate_md)
    }else{
      ev$add.dosing(dose = dose$md,start.time = dose$Delay1*24+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = "depot", rate = rate_md)
    }
  }
  ev$add.sampling(seq(0,(dose$D1)*24, by=0.1))
  ev <- ev%>%et(id=1:100) 
  
  par1 <- c(Ka = ka,
            tv.CL = cl,
            # between subject variability
            fu = fu,
            tv.Vc = vd,
            FBio = FBio,
            EC50 = ec50)
  
  inits <- c(depot=0,
             centr=0,
             peri=0,
             effect=0,
             auc = 0)
  
  omega <- diag(2)
  # diag(omega) <- c(0.4^2)
  diag(omega) <- omegaList
  dimnames(omega) <- list(NULL,c("eta.Vc","eta.CL"))
  
  sim_p  <- rxSolve(mod, par1, ev, inits, omega=omega)
  
  return(sim_p)
}


#' Run dynamic PK–PD simulation with tissue distribution and PTA analysis
#'
#' Performs a dynamic pharmacokinetic–pharmacodynamic (PK–PD) simulation
#' for a selected treatment regimen, including plasma and tissue exposure,
#' steady‑state metrics, and probability of target attainment (PTA)
#' calculations.
#'
#' @param input A Shiny `input` object containing user selections such as
#'   EC targets, tissue options, PTA thresholds, and dynamic model settings.
#' @param output A Shiny `output` object (included for interface consistency;
#'   not directly modified in this function).
#' @param controlFlow A list containing global application state, including:
#'   \itemize{
#'     \item `treatmentRecord`: Dosing regimens.
#'     \item `drugRecord`: Drug‑specific PK parameters, tissue site selection,
#'     and model flags.
#'     \item `ecHist`: Empirical EC distributions.
#'     \item `omega`: Inter‑individual variability parameters.
#'     \item `loadModel`: External population PK model definitions.
#'     \item `pkTissueTable`: Tissue partition coefficients.
#'   }
#' @param currentNo Integer. Index of the treatment arm to simulate.
#'
#' @details
#' This function executes a comprehensive PK–PD workflow:
#' \enumerate{
#'   \item Builds a dosing regimen from the selected treatment arm.
#'   \item Selects drug‑specific PK parameters and EC targets.
#'   \item Simulates plasma PK using either a core one‑compartment model
#'   or an externally defined population PK model.
#'   \item Computes concentration and AUC quantiles over time.
#'   \item Derives steady‑state exposure metrics (Cmin, Cmax, AUC).
#'   \item Projects tissue concentrations using partition coefficients.
#'   \item Calculates PTA at EC50, EC90, and user‑defined thresholds
#'   for plasma and tissues.
#' }
#'
#' Tissue exposures are calculated by scaling plasma concentrations using
#' tissue‑specific partition coefficients when available.
#'
#' Steady state is approximated as five half‑lives after treatment initiation,
#' constrained to the simulation duration.
#'
#' @return
#' A named list containing:
#' \describe{
#'   \item{drugNo}{Index of the simulated drug.}
#'   \item{pk_data}{Individual‑level PK simulation output.}
#'   \item{concentration_qt}{Plasma concentration quantiles over time.}
#'   \item{tissue_qt}{Plasma and tissue concentration quantiles (if available).}
#'   \item{c_table}{Summary PK metrics (Cmin, Cmax, AUC) by site.}
#'   \item{auc_qt}{AUC quantiles over time.}
#'   \item{ec50}{Selected EC50 value used in the simulation.}
#'   \item{ec90}{Derived EC90 value.}
#'   \item{pta50Steady}{PTA results at EC50 at steady state.}
#'   \item{pta90Steady}{PTA results at EC90 at steady state.}
#'   \item{ptaMinMax}{PTA results across EC range at steady state.}
#' }
#'
#' @examples
#' \dontrun{
#' res <- pkpdSimulationDynamic(
#'   input = input,
#'   output = output,
#'   controlFlow = controlFlow,
#'   currentNo = 1
#' )
#' }
#'
#' @importFrom shiny isolate isTruthy req
#' @importFrom dplyr group_by summarize
#' @importFrom tibble as_tibble
#' @importFrom readr parse_number
#' @export
pkpdSimulationDynamic <- function(input, output, controlFlow, currentNo){
  dose <- c()
  tempNo <- currentNo

  dose$ld <- controlFlow$treatmentRecord[[tempNo]]$ld
  dose$md <- controlFlow$treatmentRecord[[tempNo]]$md
  
  tempD1 <- controlFlow$treatmentRecord[[tempNo]]$duration
  tempII <- controlFlow$treatmentRecord[[tempNo]]$interval
  tempDelay <- controlFlow$treatmentRecord[[tempNo]]$Delay
  
  dose$D1 <- max(tempD1,floor(tempII/24))
  dose$nbr1 <- floor((tempD1*24)%/%tempII)
  dose$ii1 <- tempII
  dose$Delay1 <- tempDelay
  dose$inf1 <- controlFlow$treatmentRecord[[tempNo]]$infusion # Unlike the other parameter, it is by minutes therefore needs to be translated back to hour
  
  # We need the drug selection based on the input$drugControl_no from the dosing UI
  drugNo <- controlFlow$treatmentRecord[[tempNo]]$drugSelect
  
  fu <- controlFlow$drugRecord[[drugNo]]$fu #free fragment
  FBio <- controlFlow$drugRecord[[drugNo]]$FBio
  if(!isTruthy(FBio)){
    FBio <- 1
  }
  ka <- controlFlow$drugRecord[[drugNo]]$ka
  if(!isTruthy(ka)){
    ka <- 1
  }
  Vd <- controlFlow$drugRecord[[drugNo]]$Vd    # L; only for DrugBank and also times kg or not
  CL <- controlFlow$drugRecord[[drugNo]]$CL   # L/hr
  
  if(controlFlow$drugRecord[[drugNo]]$modelSwitch == TRUE){
    vdNo <- which(grepl("tv.V",names(controlFlow$loadModel[[drugNo]]$mod_params$theta)))[1]
    clNo <- which(grepl("tv.CL",names(controlFlow$loadModel[[drugNo]]$mod_params$theta)))[1]
    Vd <- controlFlow$loadModel[[drugNo]]$mod_params$theta[vdNo]   # L; only for DrugBank and also times kg or not
    CL <- controlFlow$loadModel[[drugNo]]$mod_params$theta[clNo]   # L/hr
  }
  # MW <- controlFlow$queryTable[controlFlow$queryTable$Name==controlFlow$drugRecord[[drugNo]]$drug,]$full_MW[1]
  tempEC50 <- 10
  if(is.na(controlFlow$drugRecord[[drugNo]]$modifyEC50)){
    tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  }else{
    tempEC50 <- controlFlow$drugRecord[[drugNo]]$modifyEC50 #Here is the original ec50 list
  }
  
  # EC50 <- exp(mean(log(tempEC50)))

  EC50 <- median(tempEC50)
  if(!is.na(controlFlow$drugRecord[[drugNo]]$modifyEC50)){
    EC50 <- controlFlow$drugRecord[[drugNo]]$modifyEC50
  }
  ecMin <- min(tempEC50)
  ecMax <- max(tempEC50)
  # ecMin <- as.numeric(controlFlow$ecRecord[[drugNo]][1,]$from)
  # ecMax <- as.numeric(controlFlow$ecRecord[[drugNo]][1,]$to)
  
  if(controlFlow$ecSelect != 'EC50'){
    ecMin <- ecMin*(90/(100-90))^(sqrt(1))
    ecMax <- ecMax*(90/(100-90))^(sqrt(1))
  }
  
  if(controlFlow$drugRecord[[drugNo]]$modelSwitch == FALSE){
    pk_data <- simulateCoreOneCompartment(dose = dose,
                                          vd = Vd,
                                          cl = CL,
                                          fu = fu,
                                          FBio = FBio,
                                          ka = ka,
                                          ec50 = EC50
                                          ,omegaList = controlFlow$omega[[drugNo]]
                                          ,ar = controlFlow$drugRecord[[drugNo]]$ar
                                          )
  }else{
    # 0108: Update the model selection 
    pk_data <- simulateReferenceModel(dose = dose, 
                                      # modelSelection = controlFlow$drugRecord[[drugNo]]$modelName,
                                      # modelRecord = controlFlow$loadModel[[drugNo]],
                                      mod_meta = controlFlow$loadModel[[drugNo]]$mod_meta,
                                      mod_settings = controlFlow$loadModel[[drugNo]]$mod_settings,
                                      mod_unit = controlFlow$loadModel[[drugNo]]$mod_unit,
                                      mod_params = controlFlow$loadModel[[drugNo]]$mod_params,
                                      mod = (controlFlow$loadModel[[drugNo]]$mod),
                                      ar = controlFlow$drugRecord[[drugNo]]$ar)
  }
  # print(head(pk_data))
  time_points <- unique(pk_data$time)
  #concentration and effect quantile df
  quantile_AUC <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  quantile_concentration <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  
  # tissueList <- input[[paste0("tissueSelection", drugNo)]]
  tissueList <- controlFlow$drugRecord[[drugNo]]$siteSelection
  tissueList <- tissueList[tissueList!="Plasma"] #tissue list exclude the plasma as it will be the total pk profile
  
  for(i in 1:length(time_points)){
    time_i <- time_points[i]
    sim_time <- pk_data[pk_data$time==time_i,] %>% na.omit
    qt <- quantile(sim_time$C_centr, prob = c(.025, .5, .975),na.rm = TRUE)
    quantile_concentration[i,2:4] <- c(qt[1], qt[2], qt[3])
    
    qt <- quantile(sim_time$auc, prob = c(.025, .5, .975),na.rm = TRUE)
    quantile_AUC[i,2:4] <- c(qt[1], qt[2], qt[3])

  }
  
  quantile_plasma <- cbind(quantile_concentration, Tissue = "Plasma")
  quantile_concentration <- cbind(quantile_concentration, site = "Total Plasma", EC50 = EC50)
  quantile_AUC <- cbind(quantile_AUC, site = "Total Plasma", EC50 = EC50)
  quantile_AUC <- quantile_AUC[is.finite(quantile_AUC$qt_50), ]
  
  #calculate the steady concentration time
  t0.5 <- log(2)*Vd/CL
  steadyTime <- ceiling(t0.5*5)+tempDelay*24 # steady state: 5 times t-half
# print(steadyTime)
# print(tempD1)
  if(steadyTime>=tempD1*24){
    steadyTime <- floor(tempD1*24-24)+tempDelay*24
  }
  minCon <- min(quantile_concentration$qt_025)
  maxCon <- max(quantile_concentration$qt_975)
  cmax <- calMaxQuantile(quantile_concentration, steadyTime, digits=2)#max(quantile_concentration$qt_50[quantile_concentration$Time >= steadyTime])
  cmin <- calMinQuantile(quantile_concentration, steadyTime, digits=2)#min(quantile_concentration$qt_50[quantile_concentration$Time >= steadyTime])
  # cmax025 <- max(quantile_concentration$qt_025[quantile_concentration$Time >= steadyTime])
  # cmin025 <- min(quantile_concentration$qt_025[quantile_concentration$Time >= steadyTime])
  # cmax975 <- max(quantile_concentration$qt_975[quantile_concentration$Time >= steadyTime])
  # cmin975 <- min(quantile_concentration$qt_975[quantile_concentration$Time >= steadyTime])
  print(calMinQuantile(quantile_concentration, steadyTime, digits=2))
  print(calMaxQuantile(quantile_concentration, steadyTime, digits=2))
  
  # check <- quantile_concentration[quantile_concentration$Time %in% c(steadyTime:(steadyTime+23)),]
  # AUC_24 <- quantile_AUC$qt_50[quantile_AUC$Time >= steadyTime & quantile_AUC$Time < (steadyTime+23)]
  # AUC_tau <- quantile_AUC$qt_50[quantile_AUC$Time >= steadyTime & quantile_AUC$Time < (steadyTime+tempII-1)]
  AUC_24 <- calAUCQuantile(quantile_AUC, steadyTime,interval=24, partition=1, digits=2)
  AUC_tau <- calAUCQuantile(quantile_AUC, steadyTime,interval=tempII, partition=1, digits=2)
  # print(calAUCQuantile(quantile_AUC, steadyTime,interval=24, digits=2))
  
  #calculating the AUC and Cmax Cmin etc.
  tempCMax <- c()
  tempCMin <- c()
  tempAUC24 <- c()
  tempAUCtau <- c()
  tempSite <- c()
  tempPK <- c()
  tissueParameter <- c()

  if("New Drug" != controlFlow$drugRecord[[drugNo]]$drug){
    tissueParameter <- controlFlow$pkTissueTable[controlFlow$pkTissueTable$chembl_id %in% controlFlow$drugTable[[drugNo]]$chembl_id,]
    tissueParameter <- tissueParameter[tissueParameter$Tissue %in% tissueList,]
  }

  if(length(tissueList)>0){
    quantile_tissue <- data.frame(Time = rep(time_points, length(tissueList)), qt_025=NA, qt_50=NA, qt_975=NA, Tissue = NA)
    tissueLen <- length(tissueList)
    
    if(nrow(tissueParameter) != 0){
      for(i in 1:nrow(quantile_concentration)){
        qt <- quantile_concentration[i, c(2:4)]
        time_i <- quantile_concentration[i, c(1)]
        tempRow <- lapply(tissueParameter$Partition.coefficient, function(x){
          return(qt*x)
        })
        quantile_tissue[(tissueLen*(i-1)+1):(tissueLen*i), 1] <- rep(time_i, tissueLen) #set the repeat time points
        tempRows <- do.call(rbind, tempRow)
        quantile_tissue[(tissueLen*(i-1)+1):(tissueLen*i), 2] <- tempRows[,1] #set the different quantile value
        quantile_tissue[(tissueLen*(i-1)+1):(tissueLen*i), 3] <- tempRows[,2] #set the different quantile value
        quantile_tissue[(tissueLen*(i-1)+1):(tissueLen*i), 4] <- tempRows[,3] #set the different quantile value
        quantile_tissue[(tissueLen*(i-1)+1):(tissueLen*i), 5] <- tissueList #set the different tissue names
      }
    }
    tempDF <- quantile_tissue %>% group_by(Tissue) %>% group_split
    for(i in 1:length(tempDF)){
      tempTissue <- tempDF[[i]]
      
      # tempCMax <- append(tempCMax, max(tempTissue$qt_50[tempTissue$Time >= steadyTime])) 
      # tempCMin <- append(tempCMin, min(tempTissue$qt_50[tempTissue$Time >= steadyTime]))
      tempCMax <- append(tempCMax, calMaxQuantile(tempTissue, steadyTime, digits=2))
      tempCMin <- append(tempCMin, calMinQuantile(tempTissue, steadyTime, digits=2))
      
      # partAUC24 <- AUC_24*tissueParameter[tissueParameter$Tissue == unique(tempTissue$Tissue),]$Partition.coefficient
      # partAUCtau <- AUC_tau*tissueParameter[tissueParameter$Tissue == unique(tempTissue$Tissue),]$Partition.coefficient
      # tempAUC24 <- append(tempAUC24, (partAUC24[length(partAUC24)] - partAUC24[1]))
      # tempAUCtau <- append(tempAUCtau, (partAUCtau[length(partAUCtau)] - partAUCtau[1]))
      tempAUC24 <- append(tempAUC24, calAUCQuantile(quantile_AUC, steadyTime,interval=24, partition=tissueParameter[tissueParameter$Tissue == unique(tempTissue$Tissue),]$Partition.coefficient, digits=2))
      tempAUCtau <- append(tempAUCtau, calAUCQuantile(quantile_AUC, steadyTime,interval=tempII, partition=tissueParameter[tissueParameter$Tissue == unique(tempTissue$Tissue),]$Partition.coefficient, digits=2))
      
      tempSite <- append(tempSite, unique(tempTissue$Tissue))
    }
    
    
    if(!any(is.na(tempDF[[1]]))){
      tempPK[["Site"]] <- c("Plasma", tissueList)
      tempPK[["Cmin (mg/L)"]] <- append(cmin, tempCMin)
      tempPK[["Cmax (mg/L)"]] <- append(cmax, tempCMax)
      tempPK[["AUCss,24 (mg*h/L)"]] <- append((AUC_24), tempAUC24) #dose*f/cl
      tempPK[["AUCss,tau (mg*h/L)"]] <- append((AUC_tau), tempAUCtau)
    }else{
      tempPK[["Site"]] <- c("Plasma")
      tempPK[["Cmin (mg/L)"]] <- cmin
      tempPK[["Cmax (mg/L)"]] <- cmax
      tempPK[["AUCss,24 (mg*h/L)"]] <- (AUC_24) #dose*f/cl
      tempPK[["AUCss,tau (mg*h/L)"]] <- (AUC_tau)
    }
  }else{
    tempPK[["Site"]] <- c("Plasma")
    tempPK[["Cmin,ss (mg/L)"]] <- cmin
    tempPK[["Cmax,ss (mg/L)"]] <- cmax
    # tempPK[["AUCss,24 (mg*h/L)"]] <- (AUC_24[length(AUC_24)] - AUC_24[1]) #dose*f/cl
    # tempPK[["AUCss,tau (mg*h/L)"]] <- (AUC_tau[length(AUC_tau)] - AUC_tau[1])
    tempPK[["AUCss,24 (mg*h/L)"]] <- (AUC_24) #dose*f/cl
    tempPK[["AUCss,tau (mg*h/L)"]] <- (AUC_tau)
  }

  results <- c()
  results$drugNo <- drugNo
  results$pk_data <- as_tibble(pk_data)
  results$concentration_qt <- quantile_concentration
  results$tissue_qt <- NULL
  if(length(tissueList)>0){
    if(!any(is.na(quantile_tissue))){
      results$tissue_qt <- rbind(quantile_plasma, quantile_tissue)
    }else{
      results$tissue_qt <- quantile_plasma
    }
  }

  results$c_table <- as_tibble(tempPK)
  results$auc_qt <- quantile_AUC
  results$ec50 <- EC50
  results$ec90 <- EC50*(90/(100-90))^(sqrt(1)) #the function is prop = 90%, EC90 = (prop/(100-prop))^(sqrt(Hill))*EC50
  
  req(input$targetThreshold)
  if(is.null(input$targetThreshold)){
    thValue <- 50
  }else{
    thValue <- parse_number(input$targetThreshold)
  }
  
  results$pta50Steady <- summarisePTA(results$pk_data, results$ec50, ptaTh = c(thValue),
                                      tau = steadyTime, steadyStay = TRUE, ecName = 'EC50')
  results$pta90Steady <- summarisePTA(results$pk_data, results$ec90, ptaTh = c(thValue),
                                      tau = steadyTime, steadyStay = TRUE)
  results$ptaMinMax <- summarisePTA(results$pk_data, c(ecMin, ecMax), ptaTh = c(thValue),
                                    tau = steadyTime, steadyStay = TRUE, exactEC = TRUE, ecName = input$targetEC)
  results$pta50Steady$Tissue <- "Plasma" 
  results$pta90Steady$Tissue <- "Plasma" 
  results$ptaMinMax$Tissue <- "Plasma" 
  
  tempPta50 <- c()
  tempPta90 <- c()
  tempPtaMinMax <- c()
  if(length(tissueList)>0){
    if(nrow(tissueParameter) !=0){
      tempPKSim <- as_tibble(pk_data)
      for(i in 1:nrow(tissueParameter)){
        tempPKSim$C_centr <- tempPKSim$C_centr * tissueParameter[i,]$Partition.coefficient
        
        tempPta50[[i]] <- summarisePTA(tempPKSim, results$ec50, ptaTh = c(thValue),
                                       tau = steadyTime, steadyStay = TRUE, ecName = 'EC50')
        tempPta50[[i]]$Tissue <- unique(tissueParameter[i,]$Tissue)
        
        tempPta90[[i]] <- summarisePTA(tempPKSim, results$ec90, ptaTh = c(thValue),
                                       tau = steadyTime, steadyStay = TRUE)
        tempPta90[[i]]$Tissue <- unique(tissueParameter[i,]$Tissue)
        
        tempPtaMinMax[[i]] <- summarisePTA(tempPKSim, c(ecMin, ecMax), ptaTh = c(thValue),
                                           tau = steadyTime, steadyStay = TRUE, exactEC = TRUE, ecName = input$targetEC)
        tempPtaMinMax[[i]]$Tissue <- unique(tissueParameter[i,]$Tissue)
      }
      
      tempPta50 <- do.call(rbind, tempPta50)
      tempPta90 <- do.call(rbind, tempPta90)
      tempPtaMinMax <- do.call(rbind, tempPtaMinMax)
      results$pta50Steady <- rbind(results$pta50Steady, tempPta50)
      results$pta90Steady <- rbind(results$pta90Steady, tempPta90)
      tempPtaMinMax$Tissue <- "Plasma"
      results$ptaMinMax <- rbind(results$ptaMinMax, tempPtaMinMax)
      results$ptaMinMax[["Tissue"]] <- rep(c("Plasma", tissueList), each = 2)
    }
  }

  return(results)
}
