set.seed(32)
rxode2::rxSetSeed(32)


#' Simulate a combined PK–viral dynamics target cell–limited (TCL) model
#'
#' Simulates pharmacokinetics (PK) and viral dynamics using a coupled
#' one‑compartment PK model and a target cell–limited (TCL) viral dynamics
#' model with a concentration‑dependent drug effect.
#'
#' @param dose A list describing the dosing regimen. Expected elements include:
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
#' @param ka Numeric. Absorption rate constant.
#' @param ec50 Numeric. Concentration corresponding to 50% drug effect.
#' @param omegaList Numeric vector of variances for inter‑individual
#'   variability on Vc and CL (default: `c(0.2^2, 0.2^2)`).
#' @param T0 Numeric. Initial number of target cells.
#' @param V0 Numeric. Initial viral load.
#' @param DAY_init Numeric. Initial simulation day (default: 5).
#' @param ar Character. Administration route, either `"IV"` or `"oral"`
#'   (default: `"IV"`).
#' @param N Integer. Number of simulated individuals (default: 100).
#'
#' @details
#' This function:
#' \enumerate{
#'   \item Combines a one‑compartment PK model and TCL viral dynamics model.
#'   \item Introduces inter‑individual variability on PK and viral parameters.
#'   \item Applies an Emax drug effect on viral production using free drug
#'   concentration.
#'   \item Simulates either IV or oral dosing using an event table.
#' }
#'
#' PK and viral dynamics are simulated simultaneously using
#' \pkg{rxode2}, with stochastic variation introduced via an omega matrix.
#'
#' Time is simulated in hours, with sampling every 0.1 hours.
#'
#' @return
#' An `rxSolve` simulation object containing individual‑level PK and viral
#' dynamics trajectories for all simulated subjects.
#'
#' @import rxode2
#' @importFrom dplyr %>%
#' @export
simulateTCLModel <- function(dose, vd, cl,fu=1, FBio = 1, ka = ka, ec50, omegaList = c(0.2^2, 0.2^2), T0, V0, DAY_init = 5,ar="IV",N=100){
  T0 <- T0
  V0 <- V0
  fu <- fu
  day_init<-DAY_init

  odePKPD <- paste(oneCompartment, tclModel)

  Params <- c(
    tv.CL = cl,         # L/hr - L/day
    tv.Vc = vd,            # L
    fu = fu,
    FBio = FBio,
    Ka = ka,
    # beta = 10^(-7)/24, #mL/hour/pfu - mL/day/pfu
    # delta = 1/24, #/hour - /day
    # rho = 100/24, #pfu/hour/cell - pfu/day/cell
    # c = 1/24, # virus clearance; /hour - /day
    beta = 10^(-8), # 1/hour/pfu
    delta = 1/24, #/hour - /day
    rho = 2.0, #pfu/hour/cell
    c = 15/24, # virus clearance; /hour - /day
    emax = 1,
    ec50 = ec50,
    gamma = 1
  )

  omega <- diag(5)
  diag(omega) <- c(omegaList, 0.1^2,0.1^2,0.1^2)
  dimnames(omega) <- list(NULL,c("eta.Vc","eta.CL","eta.b","eta.d","eta.r"))

  inits <- c(centr = 0,
             T = T0,
             I = 0,
             V = V0)

  modPKPD <- rxode2(model = odePKPD)

  inf_time_ld <- dose$inf1/60.0   # loading dose infusion time in hours, 1/60 hour = 1 minute
  inf_time_md <- dose$inf1/60.0   # maintenance dose infusion time in hours, 1/60 hour = 1 minute
  rate_ld <- dose$ld / inf_time_ld
  rate_md <- dose$md / inf_time_md
  
  ev <- eventTable()
  # ev$add.dosing(dose = dose$ld,start.time = dose$Delay1,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = 1)# loading dose
  # ev$add.dosing(dose = dose$md,start.time = dose$Delay1+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = 1)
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
  # ev$add.sampling(seq(0,(25)*24, by=1))
  ev <- ev%>%et(id=1:N)

  sim_p  <- rxSolve(modPKPD, Params, ev, inits, omega=omega)
  return(sim_p)
}

#' Simulate a PopPK library's PK and TCL viral dynamics model
#'
#' Simulates viral dynamics using a PopPK library pharmacokinetic (PK) model
#' coupled with a target cell–limited (TCL) viral dynamics model, with
#' drug effect modeled via an Emax relationship.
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
#' @param ec50 Numeric. Concentration producing 50\% of maximal drug effect.
#' @param T0 Numeric. Initial number of target cells.
#' @param V0 Numeric. Initial viral load.
#' @param mod_meta A list containing model metadata (not directly modified
#'   in this function, included for interface consistency).
#' @param mod_settings A list defining model settings, including covariate
#'   definitions and normalization constants.
#' @param mod_unit A list defining model units (not directly used here).
#' @param mod_params A list of model parameters. Must include:
#'   \itemize{
#'     \item `theta`: Fixed‑effect parameter vector.
#'     \item `omega`: Variance–covariance matrix for inter‑individual variability.
#'     \item `sigma`: Residual error specification.
#'   }
#' @param mod Character string defining the base PK model to which the TCL
#'   viral dynamics model is appended.
#' @param ar Character. Administration route, either `"IV"` or `"oral"`
#'   (default: `"IV"`).
#' @param N Integer. Number of simulated individuals (default: 100).
#'
#' @details
#' This function:
#' \enumerate{
#'   \item Appends a TCL viral dynamics model to a reference PK model.
#'   \item Initializes viral and target‑cell compartments.
#'   \item Adds variability to viral dynamic parameters and PK parameters.
#'   \item Incorporates covariate effects from `mod_settings`.
#'   \item Simulates dosing via an `rxode2` event table.
#' }
#'
#' Drug effect on viral production is described using an Emax model based
#' on free central compartment concentration.
#'
#' All simulations are performed in hours, with output sampled every
#' 0.1 hours.
#'
#' @return
#' An `rxSolve` simulation object containing population‑level PK and viral
#' dynamics trajectories for all simulated individuals.
#'
#' @import rxode2
#' @importFrom dplyr %>%
#' @importFrom stats rnorm
#' @export
simulateTCLReferenceModel <- function(dose, ec50, T0, V0, mod_meta, mod_settings, mod_unit, mod_params, mod, ar = "IV", N=100){
  
  inf_time_ld <- dose$inf1/60.0   # loading dose infusion time in hours, 1/60 hour = 1 minute
  inf_time_md <- dose$inf1/60.0   # maintenance dose infusion time in hours, 1/60 hour = 1 minute
  rate_ld <- dose$ld / inf_time_ld
  rate_md <- dose$md / inf_time_md

  mod <- rxode2(model = paste(mod, tclModel))

  inits <- rep(0,length(mod$state))
  names(inits) <- mod$state
  inits['T'] <- T0
  inits['V'] <- V0
  
  Params <- c(
    beta = 10^(-7)/24, #mL/hour/pfu - mL/day/pfu
    delta = 1/24, #/hour - /day
    rho = 100/24, #pfu/hour/cell - pfu/day/cell
    c = 1/24, # virus clearance; /hour - /day
    emax = 1,
    ec50 = ec50,
    gamma = 1
  )
  omega <- diag(3+nrow(mod_params$omega))
  diag(omega) <- c(0.1^2,0.1^2,0.1^2, diag(mod_params$omega))
  dimnames(omega) <- list(NULL,c("eta.b","eta.d","eta.r",rownames(mod_params$omega)))
  
  cov <- c()
  for(i in 1:length(mod_settings$covariate$name)){
    cov[mod_settings$covariate$name[i]] <- as.numeric(mod_settings$covariate$normalization[i])
  }
  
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
  ev <- ev%>%et(id=1:N)
  
  sim_p  <- rxSolve(mod, events = ev, params = c(mod_params$theta, cov, Params),inits = inits, omega = omega, sigma = mod_params$sigma)
  
  return(sim_p)
}


#' Run integrated PK–PD viral dynamics simulation for a treatment scenario
#'
#' Executes a full pharmacokinetic–pharmacodynamic (PK–PD) viral dynamics
#' simulation for a selected treatment arm, including control comparison,
#' concentration quantiles, viral load trajectories, and derived summary
#' metrics.
#'
#' @param input A Shiny `input` object containing user‑defined simulation
#'   settings such as viral load, cell number, EC selection, and model choice.
#' @param output A Shiny `output` object (included for interface consistency;
#'   not directly modified in this function).
#' @param controlFlow A list containing global application state, including:
#'   \itemize{
#'     \item `treatmentRecord`: Dosing regimens per treatment arm.
#'     \item `drugRecord`: Drug‑specific PK parameters and metadata.
#'     \item `ecHist`: Empirical EC distributions.
#'     \item `omega`: Inter‑individual variability definitions.
#'     \item `loadModel`: External PK model definitions (if applicable).
#'   }
#' @param currentNo Integer. Index of the current treatment arm to simulate.
#'
#' @details
#' This function performs the following steps:
#' \enumerate{
#'   \item Constructs treatment and control dosing regimens.
#'   \item Selects drug‑specific PK parameters and EC values.
#'   \item Chooses between default and clinical viral dynamics models.
#'   \item Runs population simulations using PK–TCL models.
#'   \item Computes time‑wise concentration, AUC, and viral load quantiles.
#'   \item Derives viral suppression metrics (e.g. time above threshold,
#'   log‑drop times).
#'   \item Returns structured results for downstream visualization and tables.
#' }
#'
#' Concentration and viral load quantiles are constrained to a minimum value
#' to avoid instability on log scales.
#'
#' Time is simulated in hours internally but converted to days for output
#' visualization when using the default viral dynamics model.
#'
#' @return
#' A named list containing:
#' \describe{
#'   \item{drugNo}{Index of the simulated drug.}
#'   \item{pk_data}{Individual‑level PK–viral simulation output.}
#'   \item{concentration_qt}{Time‑wise concentration quantiles.}
#'   \item{virus_qt}{Viral load quantiles for treatment and control.}
#'   \item{ec50}{Selected EC50 value used in the simulation.}
#'   \item{ec90}{Derived EC90 value.}
#'   \item{timeLimit}{Simulation duration (days).}
#'   \item{viralTable}{Summary viral suppression metrics.}
#'   \item{AUC}{Average exposure summary.}
#'   \item{delayTime}{Treatment start delay (days).}
#' }
#'
#' @examples
#' \dontrun{
#' results <- pkpdSimulationViral(
#'   input = input,
#'   output = output,
#'   controlFlow = controlFlow,
#'   currentNo = 1
#' )
#' }
#'
#' @importFrom shiny isolate isTruthy
#' @importFrom dplyr group_by summarize
#' @importFrom tibble as_tibble
#' @export
pkpdSimulationViral <- function(input, output, controlFlow, currentNo){
  dose <- c()
  tempNo <- currentNo
  
  dose$ld <- controlFlow$treatmentRecord[[tempNo]]$ld
  dose$md <- controlFlow$treatmentRecord[[tempNo]]$md
  
  tempD1 <- controlFlow$treatmentRecord[[tempNo]]$duration
  tempII <- controlFlow$treatmentRecord[[tempNo]]$interval
  tempDelay <- controlFlow$treatmentRecord[[tempNo]]$Delay
  
  dose$D1 <- max(tempD1,floor(tempII/24))
  # dose$D1 <- tempD1
  dose$nbr1 <- floor((tempD1*24)%/%tempII)
  dose$ii1 <- tempII
  dose$Delay1 <- tempDelay
  dose$inf1 <- controlFlow$treatmentRecord[[tempNo]]$infusion # Unlike the other parameter, it is by minutes therefore needs to be translated back to hour
  
  # Control Group
  doseControl <- dose
  doseControl$ld <- 0
  doseControl$md <- 0
  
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

  # if(controlFlow$drugRecord[[drugNo]]$modelSwitch == TRUE){
  #   Vd <- controlFlow$loadModel[[drugNo]]$mod_params$theta[["tv.Vc"]]   # L; only for DrugBank and also times kg or not
  #   CL <- controlFlow$loadModel[[drugNo]]$mod_params$theta[["tv.CL"]]   # L/hr
  # }

  # MW <- controlFlow$queryTable[controlFlow$queryTable$Name==controlFlow$drugRecord[[drugNo]]$drug,]$full_MW[1]
  # tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  # print(drugNo)
  # print(tempEC50)
  tempEC50 <- 10
  if(is.na(controlFlow$drugRecord[[drugNo]]$modifyEC50)){
    tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  }else{
    tempEC50 <- controlFlow$drugRecord[[drugNo]]$modifyEC50 #Here is the original ec50 list
  }
  
  EC50 <- median(tempEC50)
  if(isolate(input$virusECChoice) == "Maximum"){
    EC50 <- max(tempEC50)
  }
  if(isolate(input$virusECChoice) == "Minimum"){
    EC50 <- min(tempEC50)
  }
  if(!is.na(controlFlow$drugRecord[[drugNo]]$modifyEC50)){
    EC50 <- controlFlow$drugRecord[[drugNo]]$modifyEC50
  }
  # ecMin <- as.numeric(controlFlow$ecRecord[[drugNo]][1,]$from)
  # ecMax <- as.numeric(controlFlow$ecRecord[[drugNo]][1,]$to)
  # 
  # if(input$targetEC == 'EC50'){
  #   ecMin <- ecMin/(90/(100-90))^(sqrt(1))
  #   ecMax <- ecMax/(90/(100-90))^(sqrt(1))
  # }
  
  #0807: add a new ifelse for switching viral dynamics model for a selected drug and selected virus 
  # The condition is based on nirmatrelvir with SARS-CoV-2
  # print(input$pdViralDynamicSelection)
  if(isolate(input$pdViralDynamicSelection) == "Default"){
    if(controlFlow$drugRecord[[drugNo]]$modelSwitch == FALSE){
      pk_data <- simulateTCLModel(dose = dose,
                                  vd = Vd,
                                  cl = CL,
                                  fu = fu,
                                  FBio = FBio,
                                  ka = ka,
                                  ec50 = EC50,
                                  omegaList = controlFlow$omega[[drugNo]],
                                  T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), DAY_init = tempDelay, 
                                  ar = controlFlow$drugRecord[[drugNo]]$ar)
      pk_con <- simulateTCLModel(dose = doseControl,
                                 vd = Vd,
                                 cl = CL,
                                 fu = fu,
                                 FBio = FBio,
                                 ka = ka,
                                 ec50 = EC50,
                                 omegaList = controlFlow$omega[[drugNo]],
                                 T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), DAY_init = tempDelay,
                                 ar = controlFlow$drugRecord[[drugNo]]$ar)
    }else{
      pk_data <- simulateTCLReferenceModel(dose = dose, 
                                           ec50 = EC50,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),
                                           mod_meta = controlFlow$loadModel[[drugNo]]$mod_meta,
                                           mod_settings = controlFlow$loadModel[[drugNo]]$mod_settings,
                                           mod_unit = controlFlow$loadModel[[drugNo]]$mod_unit,
                                           mod_params = controlFlow$loadModel[[drugNo]]$mod_params,
                                           mod = (controlFlow$loadModel[[drugNo]]$mod),
                                           ar = controlFlow$drugRecord[[drugNo]]$ar)
      pk_con <- simulateTCLReferenceModel(dose = doseControl,
                                          ec50 = EC50,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),
                                          mod_meta = controlFlow$loadModel[[drugNo]]$mod_meta,
                                          mod_settings = controlFlow$loadModel[[drugNo]]$mod_settings,
                                          mod_unit = controlFlow$loadModel[[drugNo]]$mod_unit,
                                          mod_params = controlFlow$loadModel[[drugNo]]$mod_params,
                                          mod = (controlFlow$loadModel[[drugNo]]$mod),
                                          ar = controlFlow$drugRecord[[drugNo]]$ar)
    }
  }else{
    # 0807: The EC50 input is set back to median of EC50
    if(controlFlow$drugRecord[[drugNo]]$modelSwitch == FALSE){
      pk_data <- simulateClinicalTrialControl(dose, Vd, CL,fu=fu, FBio = FBio,ka = ka, ec50 = EC50, N =100,omegaList = controlFlow$omega[[drugNo]],T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), ar = controlFlow$drugRecord[[drugNo]]$ar)
      pk_con <- simulateClinicalTrialControl(doseControl, Vd, CL,fu=fu, FBio = FBio,ka = ka, ec50 = EC50, N=100,omegaList = controlFlow$omega[[drugNo]],T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), ar = controlFlow$drugRecord[[drugNo]]$ar)
    }else{
      pk_data <- simulateClinicalTrialModel(dose = dose, 
                                            ec50 = EC50,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),N =100,
                                            mod_meta = controlFlow$loadModel[[drugNo]]$mod_meta,
                                            mod_settings = controlFlow$loadModel[[drugNo]]$mod_settings,
                                            mod_unit = controlFlow$loadModel[[drugNo]]$mod_unit,
                                            mod_params = controlFlow$loadModel[[drugNo]]$mod_params,
                                            mod = (controlFlow$loadModel[[drugNo]]$mod),
                                            ar = controlFlow$drugRecord[[drugNo]]$ar)
      pk_con <- simulateClinicalTrialModel(dose = doseControl,
                                           ec50 = EC50,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),N =100,
                                           mod_meta = controlFlow$loadModel[[drugNo]]$mod_meta,
                                           mod_settings = controlFlow$loadModel[[drugNo]]$mod_settings,
                                           mod_unit = controlFlow$loadModel[[drugNo]]$mod_unit,
                                           mod_params = controlFlow$loadModel[[drugNo]]$mod_params,
                                           mod = (controlFlow$loadModel[[drugNo]]$mod),
                                           ar = controlFlow$drugRecord[[drugNo]]$ar)
    }
  }
  # print(head(pk_data))
  colnames(pk_con)[colnames(pk_con) == "time"] <- "Time"
  colnames(pk_data)[colnames(pk_data) == "time"] <- "Time"

  quantile_concentration <- pk_data%>%
    group_by(Time) %>% # Calculate everything per time
    summarize(
      qt_50  = pmax(median(C_centr), 20),          # ensure minimum value is 20
      qt_025 = pmax(quantile(C_centr, 0.025,na.rm = TRUE), 20),  # ensure minimum value is 20
      qt_975 = pmax(quantile(C_centr, 0.975,na.rm = TRUE), 20)   # ensure minimum value is 20
    )
  quantile_AUC <- pk_data%>%
    group_by(Time) %>% # Calculate everything per time
    summarize(
      qt_50  = pmax(median(auc), 20),          # ensure minimum value is 20
      qt_025 = pmax(quantile(auc, 0.025,na.rm = TRUE), 20),  # ensure minimum value is 20
      qt_975 = pmax(quantile(auc, 0.975,na.rm = TRUE), 20)   # ensure minimum value is 20
    )
  quantile_virus <- pk_data%>%
    group_by(Time) %>% # Calculate everything per time
    summarize(
      qt_50  = pmax(median(V), 20),          # ensure minimum value is 20
      qt_025 = pmax(quantile(V, 0.025,na.rm = TRUE), 20),  # ensure minimum value is 20
      qt_975 = pmax(quantile(V, 0.975,na.rm = TRUE), 20)   # ensure minimum value is 20
    )
  #control group qt
  tempControl <- pk_con %>%
    group_by(Time) %>% # Calculate everything per time
    summarize(
      qt_50  = pmax(median(V), 20),          # ensure minimum value is 20
      qt_025 = pmax(quantile(V, 0.025,na.rm = TRUE), 20),  # ensure minimum value is 20
      qt_975 = pmax(quantile(V, 0.975,na.rm = TRUE), 20)   # ensure minimum value is 20
    )
  # quantile_effect <- cbind(quantile_effect, site = "Total Plasma", EC50 = EC50)
  quantile_concentration <- cbind(quantile_concentration, site = "Total Plasma", EC50 = EC50)
  quantile_virus <- cbind(quantile_virus, group = "Treatment", EC50 = EC50)
  tempControl <- cbind(tempControl, group = "Control", EC50 = EC50)
  quantile_virus <- quantile_virus[is.finite(quantile_virus$qt_50), ]
  
  quantile_AUC <- cbind(quantile_AUC, site = "Total Plasma", EC50 = EC50)
  quantile_AUC <- quantile_AUC[is.finite(quantile_AUC$qt_50), ]
  
  #calculate the steady concentration time
  # t0.5 <- log(2)*Vd/CL
  # steadyTime <- ceiling(t0.5*5) # steady state: 5 times t-half
  # if(steadyTime>=tempD1*24){
  #   steadyTime <- floor(tempD1*24-24)
  # }
  # # check <- quantile_concentration[quantile_concentration$Time %in% c(steadyTime:(steadyTime+23)),]
  # AUC_24 <- quantile_AUC$qt_50[quantile_AUC$Time %in% c(steadyTime:(steadyTime+23))]
  # AUC_tau <- quantile_AUC$qt_50[quantile_AUC$Time %in% c(steadyTime:(steadyTime+tempII-1))]
  
  maxV <- quantile_virus[quantile_virus$qt_50 == max(quantile_virus$qt_50), ]
  maxlogV <- quantile_virus[quantile_virus$qt_50 <= max(quantile_virus$qt_50)/10, ] #log10 difference
  maxlogV <- maxlogV[maxlogV$Time>=maxV$Time,] #sanity check the max log drop time point is not the growing part
  
  # 06/07: add the tissue of the viral dyanmics
  
  tempTab <- c()
  tempTab[['Ts,mean (day)']] <- (calVLThreshold(quantile_virus, threshold = input$thresholdVirus, column = "qt_50"))/24.0
  tempTab[['Ts,min (day)']] <- (calVLThreshold(quantile_virus, threshold = input$thresholdVirus, column = "qt_025"))/24.0
  tempTab[['Ts,max (day)']] <- (calVLThreshold(quantile_virus, threshold = input$thresholdVirus, column = "qt_975"))/24.0
  tempTab[['1-log drop (day)']] <- (maxlogV$Time[1] - maxV$Time)/24.0
  
  maxV25 <- quantile_virus[quantile_virus$qt_025 == max(quantile_virus$qt_025), ]
  maxlogV25 <- quantile_virus[quantile_virus$qt_025 <= max(quantile_virus$qt_025)/10, ] #log10 difference
  maxlogV25 <- maxlogV25[maxlogV25$Time>=maxV25$Time,] #sanity check the max log drop time point is not the growing part
  maxV975 <- quantile_virus[quantile_virus$qt_975 == max(quantile_virus$qt_975), ]
  maxlogV975 <- quantile_virus[quantile_virus$qt_975 <= max(quantile_virus$qt_975)/10, ] #log10 difference
  maxlogV975 <- maxlogV975[maxlogV975$Time>=maxV975$Time,] #sanity check the max log drop time point is not the growing part
  tempTab[['95%-ile']] <- paste0("(",format((maxlogV25$Time[1] - maxV25$Time)/24.0, nsmall = 4),
                                 ", ",format((maxlogV975$Time[1] - maxV975$Time)/24.0, nsmall = 4),")")
  
  tempAUC <- c()
  # tempAUC[["AUCss,24 (mg*h/L)"]] <- append((AUC_24[length(AUC_24)] - AUC_24[1]), tempAUC24) #dose*f/cl
  # tempAUC[["AUCss,tau (mg*h/L)"]] <- append((AUC_tau[length(AUC_tau)] - AUC_tau[1]), tempAUCtau)
  # tempAUC[["AUCss,24 (mg*h/L)"]] <- (AUC_24[length(AUC_24)] - AUC_24[1]) #dose*f/cl
  # tempAUC[["AUCss,tau (mg*h/L)"]] <- (AUC_tau[length(AUC_tau)] - AUC_tau[1])
  # 0930: AUC averaging out by days
  tempAUC <- quantile_AUC[length(quantile_AUC),]
  tempAUC$qt_025 <- tempAUC$qt_025/dose$D1
  tempAUC$qt_50 <- tempAUC$qt_50/dose$D1
  tempAUC$qt_975 <- tempAUC$qt_975/dose$D1

  # quantile_virus$Time <- quantile_virus$Time/24.0
  
  results <- c()
  results$drugNo <- drugNo
  results$pk_data <- as_tibble(pk_data)
  results$concentration_qt <- quantile_concentration
  results$virus_qt <- rbind(tempControl, quantile_virus)
  results$ec50 <- EC50
  results$timeLimit <- tempD1
  results$ec90 <- EC50*(90/(100-90))^(sqrt(1)) #the function is prop = 90%, EC90 = (prop/(100-prop))^(sqrt(Hill))*EC50
  results$viralTable <- tempTab %>% as_tibble
  results$AUC <- tempAUC %>% as_tibble
  results$delayTime <- tempDelay
  
  if(input$pdViralDynamicSelection == "Default"){
    results$virus_qt$Time <- results$virus_qt$Time/24 # Translation back from hours to days
  }
  return(results)
}



############################################# New Section for Clinical Trial #############################################
#' In-vivo Viral Dynamics: https://doi.org/10.1038/s41467-024-49458-9