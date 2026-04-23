# The script for Clinical Trial Design
set.seed(32)
rxode2::rxSetSeed(32)

#' Viral Dynamic Model TCL in vivo - Control Group - SARS-CoV-2
#' Publication: Esmaeili et al. - 2024 - A unifying model to explain frequent SARS-CoV-2
simulateClinicalTrialControl <- function(dose, vd, cl,fu=1, FBio = 1, ka = ka, ec50, N, omegaList = c(0.2^2, 0.2^2), 
                                         T0 = 1e7, V0 = 3000,ar="IV"){
  T0 <- T0
  V0 <- V0
  fu <- fu
  # day_init <- dose$Delay
  day_init<-dose$Delay1
  
  inf_time_ld <- 1.0/60   # loading dose infusion time in hours, 1/60 hour = 1 minute
  inf_time_md <- 1.0/60   # maintenance dose infusion time in hours, 1/60 hour = 1 minute
  rate_ld <- dose$ld / inf_time_ld
  rate_md <- dose$md / inf_time_md
  
  odePKPD <- paste(oneCompartment, clinicalTCL)

  Params <- c(
    tv.CL = cl*24,         # L/hr - L/day
    tv.Vc = vd,            # L
    fu = fu,
    FBio = FBio,
    Ka = ka,
    
    beta = 10^-7.28,
    pi = 10^2.74,
    rho = 10^-1.62,
    psi = 10^-5.29,
    delta = 1.38,
    kappa = 4,
    c = 15,
    m = 16.4,
    
    emax  = 1,
    # ec50  = 21.8*61/10^6, # mg/mL; in-vitro EC50* potency reduction factor
    ec50 = ec50,
    gamma  = 1
  )

  omega <- diag(5)
  # diag(omega) <- c(omegaList, 0.1^2,0.1^2,0.209^2)
  diag(omega) <- c(omegaList, 0.047^2,0.565^2,0.972^2) # from Xuanlin
  dimnames(omega) <- list(NULL,c("eta.Vc","eta.CL","eta.b","eta.d","eta.r"))
  
  modPKPD <- rxode2(model = odePKPD)
  inits <- rep(0,length(modPKPD$state))
  names(inits) <- modPKPD$state
  inits['T'] <- T0
  inits['V'] <- V0
  
  inf_time_ld <- dose$inf1/60.0   # loading dose infusion time in hours, 1/60 hour = 1 minute
  inf_time_md <- dose$inf1/60.0   # maintenance dose infusion time in hours, 1/60 hour = 1 minute
  rate_ld <- dose$ld / inf_time_ld
  rate_md <- dose$md / inf_time_md
  
  ev <- eventTable()
  # ev$add.dosing(dose = dose$ld,start.time = dose$Delay1,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = 1)# loading dose
  # ev$add.dosing(dose = dose$md,start.time = dose$Delay1+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = 1)
  if(ar=="IV"){
    ev$add.dosing(dose = dose$ld,start.time = dose$Delay1,nbr.doses = 1,dosing.interval = dose$ii1/24,dosing.to = "centr", rate = rate_ld)# loading dose
  }else{
    ev$add.dosing(dose = dose$ld,start.time = dose$Delay1,nbr.doses = 1,dosing.interval = dose$ii1/24,dosing.to = "depot", rate = rate_ld)# loading dose
  }
  if(dose$nbr1 > 1){
    if(ar=="IV"){
      ev$add.dosing(dose = dose$md,start.time = dose$Delay1+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1/24,dosing.to = "centr", rate = rate_md)
    }else{
      ev$add.dosing(dose = dose$md,start.time = dose$Delay1+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1/24,dosing.to = "depot", rate = rate_md)
    }
  }
  ev$add.sampling(seq(0,(dose$D1), by=0.1))
  ev <- ev%>%et(id=1:N)
  
  sim_p  <- rxSolve(modPKPD, Params, ev, inits, omega=omega)
  return(sim_p)
}
simulateClinicalTrialModel <- function(dose, ec50, T0, V0, N, mod_meta, mod_settings, mod_unit, mod_params, mod, ar = "IV"){
  
  inf_time_ld <- dose$inf1/60.0   # loading dose infusion time in hours, 1/60 hour = 1 minute
  inf_time_md <- dose$inf1/60.0   # maintenance dose infusion time in hours, 1/60 hour = 1 minute
  rate_ld <- dose$ld / inf_time_ld
  rate_md <- dose$md / inf_time_md
  
  mod <- rxode2(model = paste(mod, clinicalTCL))
  
  inits <- rep(0,length(mod$state))
  names(inits) <- mod$state
  inits['T'] <- T0
  inits['V'] <- V0
  
  Params <- c(
    beta = 10^-7.28,
    pi = 10^2.74,
    rho = 10^-1.62,
    psi = 10^-5.29,
    delta = 1.38,
    kappa = 4,
    c = 15,
    m = 16.4,
    
    emax  = 1,
    ec50 = ec50,
    gamma  = 1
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

# Main function to start the clinical trial simulation for sample size 
simClinicalTrial <- function(input, output, controlFlow, currentNo = 1){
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
  
  # Control Group
  doseControl <- dose
  if(input$controlSelectionCT == "No Treatment"){
    doseControl$ld <- 0
    doseControl$md <- 0
  }else{
    conNo <- as.numeric(readr::parse_number(input$controlSelectionCT))
    doseControl$ld <- controlFlow$treatmentRecord[[conNo]]$ld
    doseControl$md <- controlFlow$treatmentRecord[[conNo]]$md
    
    tempD1 <- controlFlow$treatmentRecord[[conNo]]$duration
    tempII <- controlFlow$treatmentRecord[[conNo]]$interval
    tempDelay <- controlFlow$treatmentRecord[[conNo]]$Delay
    
    doseControl$D1 <- max(tempD1,floor(tempII/24))
    doseControl$nbr1 <- floor((tempD1*24)%/%tempII)
    doseControl$ii1 <- tempII
    doseControl$Delay1 <- tempDelay
    doseControl$inf1 <- controlFlow$treatmentRecord[[conNo]]$infusion # Unlike the other parameter, it is by minutes therefore needs to be translated back to hour
  }

  # We need the drug selection based on the input$drugControl_no from the dosing UI
  drugNo <- controlFlow$treatmentRecord[[tempNo]]$drugSelect
  
  fu <- controlFlow$drugRecord[[drugNo]]$fu #free fragment
  FBio <- controlFlow$drugRecord[[drugNo]]$FBio
  Vd <- controlFlow$drugRecord[[drugNo]]$Vd    # L; only for DrugBank and also times kg or not
  CL <- controlFlow$drugRecord[[drugNo]]$CL   # L/hr
  if(!isTruthy(FBio)){
    FBio <- 1
  }
  ka <- controlFlow$drugRecord[[drugNo]]$ka
  if(!isTruthy(ka)){
    ka <- 1
  }
  # if(controlFlow$drugRecord[[drugNo]]$modelSwitch == TRUE){
  #   Vd <- controlFlow$loadModel[[drugNo]]$mod_params$theta[["tv.Vc"]]   # L; only for DrugBank and also times kg or not
  #   CL <- controlFlow$loadModel[[drugNo]]$mod_params$theta[["tv.CL"]]   # L/hr
  # }
  # MW <- controlFlow$queryTable[controlFlow$queryTable$Name==controlFlow$drugRecord[[drugNo]]$drug,]$full_MW[1]
  # tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  tempEC50 <- 10
  if(is.na(controlFlow$drugRecord[[drugNo]]$modifyEC50)){
    tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  }else{
    tempEC50 <- controlFlow$drugRecord[[drugNo]]$modifyEC50 #Here is the original ec50 list
  }
  
  # EC50 <- exp(mean(log(tempEC50)))
  EC50 <- median(tempEC50) #* input$virusScaling
  if(isolate(input$virusECChoice) == "Maximum"){
    EC50 <- max(tempEC50)
  }
  if(isolate(input$virusECChoice) == "Minimum"){
    EC50 <- min(tempEC50)
  }
  if(isTruthy(controlFlow$drugRecord[[drugNo]]$modifyEC50)){
    EC50 <- controlFlow$drugRecord[[drugNo]]$modifyEC50
  }
  drugConNo <- drugNo
  # Control Group Dose
  if(input$controlSelectionCT == "No Treatment"){
    fuCon <- fu
    FBioCon <- FBio
    VdCon <- Vd
    CLCon <- CL
    kaCon <- ka
    EC50Con <- EC50
  }else{
    conNo <- as.numeric(readr::parse_number(input$controlSelectionCT))
    drugConNo <- controlFlow$treatmentRecord[[conNo]]$drugSelect
    
    fuCon <- controlFlow$drugRecord[[drugConNo]]$fu #free fragment
    FBioCon <- controlFlow$drugRecord[[drugConNo]]$FBio
    VdCon <- controlFlow$drugRecord[[drugConNo]]$Vd    # L; only for DrugBank and also times kg or not
    CLCon <- controlFlow$drugRecord[[drugConNo]]$CL   # L/hr
    if(!isTruthy(FBioCon)){
      FBioCon <- 1
    }
    kaCon <- controlFlow$drugRecord[[drugConNo]]$ka
    if(!isTruthy(kaCon)){
      kaCon <- 1
    }
    
    if(controlFlow$drugRecord[[drugConNo]]$modelSwitch == TRUE){
      VdCon <- controlFlow$loadModel[[drugConNo]]$mod_params$theta[["tv.Vc"]]   # L; only for DrugBank and also times kg or not
      CLCon <- controlFlow$loadModel[[drugConNo]]$mod_params$theta[["tv.CL"]]   # L/hr
    }
    # MW <- controlFlow$queryTable[controlFlow$queryTable$Name==controlFlow$drugRecord[[drugConNo]]$drug,]$full_MW[1]
    tempEC50Con <- as.numeric(controlFlow$ecHist[[drugConNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
    # EC50 <- exp(mean(log(tempEC50)))
    EC50Con <- median(tempEC50Con) #* input$virusScaling
    if(isTruthy(controlFlow$drugRecord[[drugConNo]]$modifyEC50)){
      EC50Con <- controlFlow$drugRecord[[drugConNo]]$modifyEC50
    }
  }
  
  nProportion <- input$controlGroupCT/input$treatmentGroupCT #input the ratio between control and treatment group
  power <- input$powerCT/100.0
  N <- 50 # initial sample number
  prop <- 0.1   #initial power set to 0.1
  previousN <- 100 #initial historical sample number
  previousProp <- 0.1 #initial historical power
  newN <- 100 #initial new sample number 
  nSim <- 100 #initial simulation times. The tolerance is 1/nSim
  controlGroupRec <- c()
  treatmentGroupRec <- c()
  controlMeanRec <- c()
  treatmentMeanRec <- c()
  controlSDRec <- c()
  treatmentSDRec <- c()
  simRec <- c()
  
  progressDelta <- nSim/2
  larTime <- 1
  while (abs(prop-power)>= 1/nSim) { # 1-beta = power
    #record the previous simulated power
    previousProp <- prop
    
    simRecord <- rep(0,nSim)
    for(i in 1:nSim){
      set.seed(i)
      rxSetSeed(i)
      
      controlGroup <- suppressWarnings(
        if(controlFlow$drugRecord[[drugConNo]]$modelSwitch == FALSE){
          if(isolate(input$pdViralDynamicSelection) != "Default"){
            # simulateClinicalTrialControl(doseControl, VdCon, CLCon,fu=fuCon, FBio = FBioCon, ec50 = EC50Con, N=input$controlGroupPower)
            simulateClinicalTrialControl(doseControl, VdCon, CLCon,fu=fuCon, FBio = FBioCon,ka = kaCon, ec50 = EC50Con, N =N,omegaList = controlFlow$omega[[drugConNo]],
                                         T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), ar = controlFlow$drugRecord[[drugConNo]]$ar)
          }else{
            # simulateTCLModel(dose = doseControl,vd = VdCon,cl = CLCon,fu = fuCon,FBio = FBioCon,ec50 = EC50Con,T0 = 1e7, V0 = 3000, DAY_init = doseControl$Delay1)
            simulateTCLModel(dose = doseControl,vd = VdCon,cl = CLCon,fu = fuCon,FBio = FBioCon,ka = kaCon,ec50 = EC50Con,omegaList = controlFlow$omega[[drugConNo]],
                             T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), DAY_init = doseControl$Delay1, ar = controlFlow$drugRecord[[drugConNo]]$ar,N =N)
          }
        }else{
          if(isolate(input$pdViralDynamicSelection) != "Default"){
            simulateClinicalTrialModel(dose = doseControl,
                                       ec50 = EC50Con,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),N =N,
                                       mod_meta = controlFlow$loadModel[[drugConNo]]$mod_meta,
                                       mod_settings = controlFlow$loadModel[[drugConNo]]$mod_settings,
                                       mod_unit = controlFlow$loadModel[[drugConNo]]$mod_unit,
                                       mod_params = controlFlow$loadModel[[drugConNo]]$mod_params,
                                       mod = (controlFlow$loadModel[[drugConNo]]$mod),
                                       ar = controlFlow$drugRecord[[drugConNo]]$ar)
          }else{
            simulateTCLReferenceModel(dose = doseControl,
                                      ec50 = EC50Con,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),
                                      mod_meta = controlFlow$loadModel[[drugConNo]]$mod_meta,
                                      mod_settings = controlFlow$loadModel[[drugConNo]]$mod_settings,
                                      mod_unit = controlFlow$loadModel[[drugConNo]]$mod_unit,
                                      mod_params = controlFlow$loadModel[[drugConNo]]$mod_params,
                                      mod = (controlFlow$loadModel[[drugConNo]]$mod),
                                      ar = controlFlow$drugRecord[[drugConNo]]$ar, N = N)
          }
        }
        
      )
      treatmentGroup <- suppressWarnings(
        if(controlFlow$drugRecord[[drugConNo]]$modelSwitch == FALSE){
          if(isolate(input$pdViralDynamicSelection) != "Default"){
            simulateClinicalTrialControl(dose, Vd, CL,fu=fu, FBio = FBio,ka = ka, ec50 = EC50, N =N/nProportion,omegaList = controlFlow$omega[[drugNo]],
                                         T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), ar = controlFlow$drugRecord[[drugNo]]$ar)
            #dose, vd, cl,fu=1, FBio = 1, ka = ka, ec50, N, omegaList = c(0.2^2, 0.2^2), T0 = 1e7, V0 = 3000,ar="IV"
          }else{
            simulateTCLModel(dose = dose,vd = Vd,cl = CL,fu = fu,FBio = FBio,ka = ka,ec50 = EC50,omegaList = controlFlow$omega[[drugNo]],
                             T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), DAY_init = dose$Delay1, ar = controlFlow$drugRecord[[drugNo]]$ar,N =N/nProportion)
          }
        }else{
          if(isolate(input$pdViralDynamicSelection) != "Default"){
            simulateClinicalTrialModel(dose = dose,
                                       ec50 = EC50,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),N =N/nProportion,
                                       mod_meta = controlFlow$loadModel[[drugNo]]$mod_meta,
                                       mod_settings = controlFlow$loadModel[[drugNo]]$mod_settings,
                                       mod_unit = controlFlow$loadModel[[drugNo]]$mod_unit,
                                       mod_params = controlFlow$loadModel[[drugNo]]$mod_params,
                                       mod = (controlFlow$loadModel[[drugNo]]$mod),
                                       ar = controlFlow$drugRecord[[drugNo]]$ar)
          }else{
            simulateTCLReferenceModel(dose = dose,
                                      ec50 = EC50,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),
                                      mod_meta = controlFlow$loadModel[[drugNo]]$mod_meta,
                                      mod_settings = controlFlow$loadModel[[drugNo]]$mod_settings,
                                      mod_unit = controlFlow$loadModel[[drugNo]]$mod_unit,
                                      mod_params = controlFlow$loadModel[[drugNo]]$mod_params,
                                      mod = (controlFlow$loadModel[[drugNo]]$mod),
                                      ar = controlFlow$drugRecord[[drugNo]]$ar, N =N/nProportion)
          }
        }

      )
      
      vg1 <- c()
      vg2 <- c()
      if(input$endpointCT == "AVL"){
        vg1 <- (controlGroup[controlGroup$time==max(controlGroup$time),]$V) #control group
        vg2 <- (treatmentGroup[treatmentGroup$time==max(treatmentGroup$time),]$V) #treatment group
        vg1 <- log10(vg1+1e-7)
        vg2 <- log10(vg2+1e-7)
      }
      if(input$endpointCT == "AUC"){
        vg1 <- (controlGroup[controlGroup$time==max(controlGroup$time),]$auc)-(controlGroup[controlGroup$time==dose$Delay1,]$auc) #control group
        vg2 <- (treatmentGroup[treatmentGroup$time==max(treatmentGroup$time),]$auc)-(treatmentGroup[treatmentGroup$time==dose$Delay1,]$auc) #treatment group
        vg1 <- log10(vg1+1e-7)
        vg2 <- log10(vg2+1e-7)
      }
      com <- switch(input$testSelectionCT,
                    "t" = t.test(vg1, vg2, alternative = "greater"),
                    "wilcox" = wilcox.test(vg1, vg2,alternative = "greater"),
                    stop("Invalid test type"))
      # if(com$p.value < isolate(input$significanceCT)/isolate(input$tolPower)){#alpha with Bonferonni correction
      #   simRecord[i] <- 1
      # } 
      if(com$p.value < isolate(input$significanceCT)/nSim){#alpha with Bonferonni correction
        simRecord[i] <- 1
      } 
    }
    
    tempControl <- controlGroup %>%
      group_by(time) %>% # Calculate everything per time
      summarize(
        qt_50  = pmax(median(V), 20),          # ensure minimum value is 20
        qt_025 = pmax(quantile(V, 0.025,na.rm = TRUE), 20),  # ensure minimum value is 20
        qt_975 = pmax(quantile(V, 0.975,na.rm = TRUE), 20)   # ensure minimum value is 20
      )
    controlGroupRec <- rbind(controlGroupRec, tempControl)
    tempTreatment <- treatmentGroup %>%
      group_by(time) %>% # Calculate everything per time
      summarize(
        qt_50  = pmax(median(V), 20),          # ensure minimum value is 20
        qt_025 = pmax(quantile(V, 0.025,na.rm = TRUE), 20),  # ensure minimum value is 20
        qt_975 = pmax(quantile(V, 0.975,na.rm = TRUE), 20)   # ensure minimum value is 20
      )
    treatmentGroupRec <- rbind(treatmentGroupRec, tempTreatment)
    
    if(N==50){
      # controlGroupRec <- controlGroup
      # treatmentGroupRec <- treatmentGroup
      vg11 <- na.omit(vg1)
      vg22 <- na.omit(vg2)
      simRec <- cohen.d(vg22, vg11, pooled = TRUE, hedges.correction = FALSE) #comparing the treatment (vg2) to the control group (vg1)
      controlMeanRec <- mean(vg1, na.rm = TRUE)
      treatmentMeanRec <- mean(vg2, na.rm = TRUE)
      controlSDRec <- sd(vg1, na.rm = TRUE)
      treatmentSDRec <- sd(vg2, na.rm = TRUE)
    }
    prop <- sum(simRecord)/nSim # represent the detection power
    
    # If power larger than the expected power, decrease the sample size 
    # If power smaller than the defined power, increase the sample size
    # if(N < previousN){
    #   deltaN <- abs(N-previousN)/2
    # }else{
    #   deltaN <- N
    # }
    cat(paste(N," current N", previousN, " old N","\n"))
    deltaN <- abs(N-previousN)/2
    if((N - previousN)>0){
      # deltaN <- N^larTime
      larTime <- larTime+1
    }else{
      larTime <- 1
    }
    
    if(deltaN < 1){
      deltaN = 1
    }
    update_modal_progress(1-previousProp,text = paste0("Searching: ",100-previousProp*100, "%"))
    progressDelta <- deltaN+progressDelta
    
    if(prop > power){
      newN <- N-deltaN
    }
    if(prop < power){
      newN <- N+deltaN^larTime
    }
    if((previousProp < power && prop>power) && deltaN==1){ #force the loop stops when deltaN is 1 and the power is fluctuated from lower than power to higher.
      break
    }
    cat(paste(N," power", prop, " deltaN", deltaN, "\n"))
    
    previousN <- (N)
    N <- ceiling(newN)
    #set up a minimum number
    if(N <= 3){ #break the loop when the N is lower than the lower bound of sample size
      break
    }
  }

  z_value <- qnorm(p = 0.975)
  vpc_control <- controlGroupRec %>% group_by(time) %>%
    summarize(
      N_50 = n(),
      mean_50 = mean(qt_50, na.rm = TRUE),
      sd_50 = sd(qt_50, na.rm = TRUE),
      se_50 = sd_50 / sqrt(N_50),
      ci_lower_50 = mean_50 - z_value * se_50,
      ci_upper_50 = mean_50 + z_value * se_50,
      
      N_25 = n(),
      mean_25 = mean(qt_025, na.rm = TRUE),
      sd_25 = sd(qt_025, na.rm = TRUE),
      se_25 = sd_25 / sqrt(N_25),
      ci_lower_25 = mean_25 - z_value * se_25,
      ci_upper_25 = mean_25 + z_value * se_25,
      
      N_75 = n(),
      mean_75 = mean(qt_975, na.rm = TRUE),
      sd_75 = sd(qt_975, na.rm = TRUE),
      se_75 = sd_75 / sqrt(N_75),
      ci_lower_75 = mean_75 - z_value * se_75,
      ci_upper_75 = mean_75 + z_value * se_75,
      
      init = -1
    )
  vpc_treatment <- treatmentGroupRec %>% group_by(time) %>%
    summarize(
      N_50 = n(),
      mean_50 = mean(qt_50, na.rm = TRUE),
      sd_50 = sd(qt_50, na.rm = TRUE),
      se_50 = sd_50 / sqrt(N_50),
      ci_lower_50 = mean_50 - z_value * se_50,
      ci_upper_50 = mean_50 + z_value * se_50,
      
      N_25 = n(),
      mean_25 = mean(qt_025, na.rm = TRUE),
      sd_25 = sd(qt_025, na.rm = TRUE),
      se_25 = sd_25 / sqrt(N_25),
      ci_lower_25 = mean_25 - z_value * se_25,
      ci_upper_25 = mean_25 + z_value * se_25,
      
      N_75 = n(),
      mean_75 = mean(qt_975, na.rm = TRUE),
      sd_75 = sd(qt_975, na.rm = TRUE),
      se_75 = sd_75 / sqrt(N_75),
      ci_lower_75 = mean_75 - z_value * se_75,
      ci_upper_75 = mean_75 + z_value * se_75,
      
      init = currentNo
    )
  if(max(vpc_treatment$time) == (dose$D1)*24){
    vpc_treatment$time <- as.numeric(as.character(vpc_treatment$time)) / 24.0
  }
  if(max(vpc_control$time) == (doseControl$D1)*24){
    vpc_control$time <- as.numeric(as.character(vpc_control$time)) / 24.0
  }
  
  result <- c()
  result$controlN <- ceiling(previousN)
  result$treatmentN <- ceiling(previousN/nProportion)
  result$effectSize <- simRec
  result$controlMean <- controlMeanRec
  result$treatmentMean <- treatmentMeanRec
  result$controlSD <- controlSDRec
  result$treatmentSD <- treatmentSDRec
  result$timeLimit <- tempD1
  # result$simulation <- simulationResult
  # result$quantile_treatment <- quantile_treatment
  result$vpc_treatment <- rbind(vpc_control, vpc_treatment)
  return(result)
}


empiricalPower <- function(input, output, controlFlow, currentNo = 1){
  # Treatment Group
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
  dose$inf1 <- controlFlow$treatmentRecord[[tempNo]]$infusion
  
  # Control Group
  doseControl <- dose
  if(input$controlSelectionPower == "No Treatment"){
    doseControl$ld <- 0
    doseControl$md <- 0
  }else{
    conNo <- as.numeric(readr::parse_number(input$controlSelectionPower))
    doseControl$ld <- controlFlow$treatmentRecord[[conNo]]$ld
    doseControl$md <- controlFlow$treatmentRecord[[conNo]]$md
    
    tempD1 <- controlFlow$treatmentRecord[[conNo]]$duration
    tempII <- controlFlow$treatmentRecord[[conNo]]$interval
    tempDelay <- controlFlow$treatmentRecord[[conNo]]$Delay
    
    doseControl$D1 <- max(tempD1,floor(tempII/24))
    doseControl$nbr1 <- floor((tempD1*24)%/%tempII)
    doseControl$ii1 <- tempII
    doseControl$Delay1 <- tempDelay
    doseControl$inf1 <- controlFlow$treatmentRecord[[conNo]]$infusion
  }
  
  # We need the drug selection based on the input$drugControl_no from the dosing UI
  drugNo <- controlFlow$treatmentRecord[[tempNo]]$drugSelect
  
  fu <- controlFlow$drugRecord[[drugNo]]$fu #free fragment
  FBio <- controlFlow$drugRecord[[drugNo]]$FBio
  Vd <- controlFlow$drugRecord[[drugNo]]$Vd    # L; only for DrugBank and also times kg or not
  CL <- controlFlow$drugRecord[[drugNo]]$CL   # L/hr

  if(!isTruthy(FBio)){
    FBio <- 1
  }
  ka <- controlFlow$drugRecord[[drugNo]]$ka
  if(!isTruthy(ka)){
    ka <- 1
  }
  # if(controlFlow$drugRecord[[drugNo]]$modelSwitch == TRUE){
  #   Vd <- controlFlow$loadModel[[drugNo]]$mod_params$theta[["tv.Vc"]]   # L; only for DrugBank and also times kg or not
  #   CL <- controlFlow$loadModel[[drugNo]]$mod_params$theta[["tv.CL"]]   # L/hr
  # }
  # MW <- controlFlow$queryTable[controlFlow$queryTable$Name==controlFlow$drugRecord[[drugNo]]$drug,]$full_MW[1]
  # tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  tempEC50 <- 10
  if(is.na(controlFlow$drugRecord[[drugNo]]$modifyEC50)){
    tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  }else{
    tempEC50 <- controlFlow$drugRecord[[drugNo]]$modifyEC50 #Here is the original ec50 list
  }
  
  # EC50 <- exp(mean(log(tempEC50)))
  EC50 <- median(tempEC50) #* input$virusScaling
  if(isolate(input$virusECChoice) == "Maximum"){
    EC50 <- max(tempEC50)
  }
  if(isolate(input$virusECChoice) == "Minimum"){
    EC50 <- min(tempEC50)
  }
  if(isTruthy(controlFlow$drugRecord[[drugNo]]$modifyEC50)){
    EC50 <- controlFlow$drugRecord[[drugNo]]$modifyEC50
  }
  drugConNo <- drugNo
  # Control Group Dose
  if(input$controlSelectionPower == "No Treatment"){
    fuCon <- fu
    FBioCon <- FBio
    VdCon <- Vd
    CLCon <- CL
    kaCon <- ka
    EC50Con <- EC50
    
  }else{
    conNo <- as.numeric(readr::parse_number(input$controlSelectionPower))
    drugConNo <- controlFlow$treatmentRecord[[conNo]]$drugSelect
    
    fuCon <- controlFlow$drugRecord[[drugConNo]]$fu #free fragment
    FBioCon <- controlFlow$drugRecord[[drugConNo]]$FBio
    VdCon <- controlFlow$drugRecord[[drugConNo]]$Vd    # L; only for DrugBank and also times kg or not
    CLCon <- controlFlow$drugRecord[[drugConNo]]$CL   # L/hr
    # FBio <- controlFlow$drugRecord[[drugConNo]]$FBio
    if(!isTruthy(FBioCon)){
      FBioCon <- 1
    }
    kaCon <- controlFlow$drugRecord[[drugConNo]]$ka
    if(!isTruthy(kaCon)){
      kaCon <- 1
    }
    
    if(controlFlow$drugRecord[[drugConNo]]$modelSwitch == TRUE){
      VdCon <- controlFlow$loadModel[[drugConNo]]$mod_params$theta[["tv.Vc"]]   # L; only for DrugBank and also times kg or not
      CLCon <- controlFlow$loadModel[[drugConNo]]$mod_params$theta[["tv.CL"]]   # L/hr
    }
    # MW <- controlFlow$queryTable[controlFlow$queryTable$Name==controlFlow$drugRecord[[drugConNo]]$drug,]$full_MW[1]
    tempEC50Con <- as.numeric(controlFlow$ecHist[[drugConNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
    # EC50 <- exp(mean(log(tempEC50)))
    EC50Con <- median(tempEC50Con) #* input$virusScaling
    if(isTruthy(controlFlow$drugRecord[[drugConNo]]$modifyEC50)){
      EC50Con <- controlFlow$drugRecord[[drugConNo]]$modifyEC50
    }
  }
  
  # nProportion <- input$controlGroupCT/input$treatmentGroupCT #input the ratio between control and treatment group
  prop <- 0.1   #initial power set to 0.1
  previousN <- 1 #initial historical sample number
  previousProp <- 0.1 #initial historical power
  newN <- 100 #initial new sample number 
  nSim <- input$tolPower #initial simulation times. The tolerance is 1/nSim

  controlRec <- c()
  treatmentRec <- c()
  simRecord <- rep(0,nSim)

  for(i in 1:nSim){
    update_modal_progress(i/nSim, text = paste0("Simulation round: ",i,"/",nSim))
    set.seed(i)
    rxSetSeed(i)
    # req(input$virusFamilyInput)
    
    controlGroup <- suppressWarnings(
      if(controlFlow$drugRecord[[drugConNo]]$modelSwitch == FALSE){
        if(isolate(input$pdViralDynamicSelection) != "Default"){
          # simulateClinicalTrialControl(doseControl, VdCon, CLCon,fu=fuCon, FBio = FBioCon, ec50 = EC50Con, N=input$controlGroupPower)
          simulateClinicalTrialControl(doseControl, VdCon, CLCon,fu=fuCon, FBio = FBioCon,ka = kaCon, ec50 = EC50Con, N =isolate(input$controlGroupPower),omegaList = controlFlow$omega[[drugConNo]],
                                       T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), ar = controlFlow$drugRecord[[drugConNo]]$ar)
        }else{
          # simulateTCLModel(dose = doseControl,vd = VdCon,cl = CLCon,fu = fuCon,FBio = FBioCon,ec50 = EC50Con,T0 = 1e7, V0 = 3000, DAY_init = doseControl$Delay1)
          simulateTCLModel(dose = doseControl,vd = VdCon,cl = CLCon,fu = fuCon,FBio = FBioCon,ka = kaCon,ec50 = EC50Con,omegaList = controlFlow$omega[[drugConNo]],
                           T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), DAY_init = doseControl$Delay1, ar = controlFlow$drugRecord[[drugConNo]]$ar,N =isolate(input$controlGroupPower))
        }
      }else{
        if(isolate(input$pdViralDynamicSelection) != "Default"){
          simulateClinicalTrialModel(dose = doseControl,
                                     ec50 = EC50Con,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),N =isolate(input$controlGroupPower),
                                     mod_meta = controlFlow$loadModel[[drugConNo]]$mod_meta,
                                     mod_settings = controlFlow$loadModel[[drugConNo]]$mod_settings,
                                     mod_unit = controlFlow$loadModel[[drugConNo]]$mod_unit,
                                     mod_params = controlFlow$loadModel[[drugConNo]]$mod_params,
                                     mod = (controlFlow$loadModel[[drugConNo]]$mod),
                                     ar = controlFlow$drugRecord[[drugConNo]]$ar)
        }else{
          simulateTCLReferenceModel(dose = doseControl,
                                    ec50 = EC50Con,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),
                                    mod_meta = controlFlow$loadModel[[drugConNo]]$mod_meta,
                                    mod_settings = controlFlow$loadModel[[drugConNo]]$mod_settings,
                                    mod_unit = controlFlow$loadModel[[drugConNo]]$mod_unit,
                                    mod_params = controlFlow$loadModel[[drugConNo]]$mod_params,
                                    mod = (controlFlow$loadModel[[drugConNo]]$mod),
                                    ar = controlFlow$drugRecord[[drugConNo]]$ar, N = isolate(input$controlGroupPower))
        }
      }
      
    )
    treatmentGroup <- suppressWarnings(
      if(controlFlow$drugRecord[[drugConNo]]$modelSwitch == FALSE){
        if(isolate(input$pdViralDynamicSelection) != "Default"){
          simulateClinicalTrialControl(dose, Vd, CL,fu=fu, FBio = FBio,ka = ka, ec50 = EC50, N =isolate(input$treatmentGroupPower),omegaList = controlFlow$omega[[drugNo]],
                                       T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), ar = controlFlow$drugRecord[[drugNo]]$ar)
          #dose, vd, cl,fu=1, FBio = 1, ka = ka, ec50, N, omegaList = c(0.2^2, 0.2^2), T0 = 1e7, V0 = 3000,ar="IV"
        }else{
          simulateTCLModel(dose = dose,vd = Vd,cl = CL,fu = fu,FBio = FBio,ka = ka,ec50 = EC50,omegaList = controlFlow$omega[[drugNo]],
                           T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad), DAY_init = dose$Delay1, ar = controlFlow$drugRecord[[drugNo]]$ar,N =isolate(input$treatmentGroupPower))
        }
      }else{
        if(isolate(input$pdViralDynamicSelection) != "Default"){
          simulateClinicalTrialModel(dose = dose,
                                     ec50 = EC50,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),N =isolate(input$treatmentGroupPower),
                                     mod_meta = controlFlow$loadModel[[drugNo]]$mod_meta,
                                     mod_settings = controlFlow$loadModel[[drugNo]]$mod_settings,
                                     mod_unit = controlFlow$loadModel[[drugNo]]$mod_unit,
                                     mod_params = controlFlow$loadModel[[drugNo]]$mod_params,
                                     mod = (controlFlow$loadModel[[drugNo]]$mod),
                                     ar = controlFlow$drugRecord[[drugNo]]$ar)
        }else{
          simulateTCLReferenceModel(dose = dose,
                                    ec50 = EC50,T0 = isolate(input$cellNumber), V0 = isolate(input$viralLoad),
                                    mod_meta = controlFlow$loadModel[[drugNo]]$mod_meta,
                                    mod_settings = controlFlow$loadModel[[drugNo]]$mod_settings,
                                    mod_unit = controlFlow$loadModel[[drugNo]]$mod_unit,
                                    mod_params = controlFlow$loadModel[[drugNo]]$mod_params,
                                    mod = (controlFlow$loadModel[[drugNo]]$mod),
                                    ar = controlFlow$drugRecord[[drugNo]]$ar, N =isolate(input$treatmentGroupPower))
        }
      }
      
    )

    tempControl <- controlGroup %>%
      group_by(time) %>% # Calculate everything per time
      summarize(
        qt_50  = pmax(median(V), 20),          # ensure minimum value is 20
        qt_025 = pmax(quantile(V, 0.025,na.rm = TRUE), 20),  # ensure minimum value is 20
        qt_975 = pmax(quantile(V, 0.975,na.rm = TRUE), 20)   # ensure minimum value is 20
      )
    controlRec <- rbind(controlRec, tempControl)

    tempTreatment <- treatmentGroup %>%
      group_by(time) %>% # Calculate everything per time
      summarize(
        qt_50  = pmax(median(V), 20),          # ensure minimum value is 20
        qt_025 = pmax(quantile(V, 0.025,na.rm = TRUE), 20),  # ensure minimum value is 20
        qt_975 = pmax(quantile(V, 0.975,na.rm = TRUE), 20)   # ensure minimum value is 20
      )
    treatmentRec <- rbind(treatmentRec, tempTreatment)
    
    vg1 <- c()
    vg2 <- c()
    if(input$endpointPower == "AVL"){
      vg1 <- (controlGroup[controlGroup$time==max(controlGroup$time),]$V) #control group
      vg2 <- (treatmentGroup[treatmentGroup$time==max(treatmentGroup$time),]$V) #treatment group
      vg1 <- log10(vg1)
      vg2 <- log10(vg2)
    }
    if(input$endpointPower == "AUC"){
      vg1 <- (controlGroup[controlGroup$time==max(controlGroup$time),]$auc)-(controlGroup[controlGroup$time==dose$Delay1,]$auc) #control group
      vg2 <- (treatmentGroup[treatmentGroup$time==max(treatmentGroup$time),]$auc)-(treatmentGroup[treatmentGroup$time==dose$Delay1,]$auc) #treatment group
      vg1 <- log10(vg1)
      vg2 <- log10(vg2)
    }
    
    com <- switch(input$testSelectionPower,
                  "t" = t.test(vg1, vg2,alternative = "greater"),
                  "wilcox" = wilcox.test(vg1, vg2,alternative = "greater"),
                  stop("Invalid test type"))
    if(com$p.value < isolate(input$significancePower)/isolate(input$tolPower)){#alpha with Bonferroni correction
      simRecord[i] <- 1
    }
    # if(com$p.value < isolate(input$significancePower)){#alpha with Bonferroni correction
    #   simRecord[i] <- 1
    # } 
  }
  prop <- sum(simRecord)/nSim # represent the detection power

  z_value <- qnorm(p = 0.975)
  vpc_control <- controlRec %>% group_by(time) %>%
    summarize(
      N_50 = n(),
      mean_50 = mean(qt_50, na.rm = TRUE),
      sd_50 = sd(qt_50, na.rm = TRUE),
      se_50 = sd_50 / sqrt(N_50),
      ci_lower_50 = mean_50 - z_value * se_50,
      ci_upper_50 = mean_50 + z_value * se_50,
      
      N_25 = n(),
      mean_25 = mean(qt_025, na.rm = TRUE),
      sd_25 = sd(qt_025, na.rm = TRUE),
      se_25 = sd_25 / sqrt(N_25),
      ci_lower_25 = mean_25 - z_value * se_25,
      ci_upper_25 = mean_25 + z_value * se_25,
      
      N_75 = n(),
      mean_75 = mean(qt_975, na.rm = TRUE),
      sd_75 = sd(qt_975, na.rm = TRUE),
      se_75 = sd_75 / sqrt(N_75),
      ci_lower_75 = mean_75 - z_value * se_75,
      ci_upper_75 = mean_75 + z_value * se_75,
      
      init = "Control"
    )
  vpc_treatment <- treatmentRec %>% group_by(time) %>%
    summarize(
      N_50 = n(),
      mean_50 = mean(qt_50, na.rm = TRUE),
      sd_50 = sd(qt_50, na.rm = TRUE),
      se_50 = sd_50 / sqrt(N_50),
      ci_lower_50 = mean_50 - z_value * se_50,
      ci_upper_50 = mean_50 + z_value * se_50,
      
      N_25 = n(),
      mean_25 = mean(qt_025, na.rm = TRUE),
      sd_25 = sd(qt_025, na.rm = TRUE),
      se_25 = sd_25 / sqrt(N_25),
      ci_lower_25 = mean_25 - z_value * se_25,
      ci_upper_25 = mean_25 + z_value * se_25,
      
      N_75 = n(),
      mean_75 = mean(qt_975, na.rm = TRUE),
      sd_75 = sd(qt_975, na.rm = TRUE),
      se_75 = sd_75 / sqrt(N_75),
      ci_lower_75 = mean_75 - z_value * se_75,
      ci_upper_75 = mean_75 + z_value * se_75,
      
      init = paste("Treatment",currentNo)
    )
  if(max(vpc_treatment$time) > (dose$D1+dose$Delay1)){
    vpc_treatment$time <- as.numeric(as.character(vpc_treatment$time)) / 24.0
  }
  if(max(vpc_control$time) > (doseControl$D1+doseControl$Delay1)){
    vpc_control$time <- as.numeric(as.character(vpc_control$time)) / 24.0
  }
  quantile_control <- controlGroup %>%
    group_by(time) %>% # Calculate everything per time
    summarize(
      qt_50  = pmax(median(V), 20),          # ensure minimum value is 20
      qt_025 = pmax(quantile(V, 0.025,na.rm = TRUE), 20),  # ensure minimum value is 20
      qt_975 = pmax(quantile(V, 0.975,na.rm = TRUE), 20)   # ensure minimum value is 20
    ) # 97.5 percentile
  quantile_treatment <- treatmentGroup %>%
    group_by(time) %>% # Calculate everything per time
    summarize(
      qt_50  = pmax(median(V), 20),          # ensure minimum value is 20
      qt_025 = pmax(quantile(V, 0.025,na.rm = TRUE), 20),  # ensure minimum value is 20
      qt_975 = pmax(quantile(V, 0.975,na.rm = TRUE), 20)   # ensure minimum value is 20
    ) # 97.5 percentile
  quantile_control <- cbind(quantile_control, data.frame(init = -1))
  quantile_treatment <- cbind(quantile_treatment, data.frame(init = currentNo))
  simulationResult <- rbind(quantile_control, quantile_treatment)
  simulationResult$Time <- simulationResult$Time
  # simulationResult$init <- as.factor(simulationResult$init)

  vg22 <- na.omit(vg2)
  vg11 <- na.omit(vg1)
  simRec <- cohen.d(vg22, vg11, pooled = TRUE, hedges.correction = FALSE)#comparing the treatment (vg2) to the control group (vg1)
  controlMeanRec <- mean(vg1, na.rm = TRUE)
  treatmentMeanRec <- mean(vg2, na.rm = TRUE)
  controlSDRec <- sd(vg1, na.rm = TRUE)
  treatmentSDRec <- sd(vg2, na.rm = TRUE)
  
  result <- c()
  result$power <- prop*100.0 #change the prop to percentage
  result$effectSize <- simRec
  result$controlMean <- controlMeanRec
  result$treatmentMean <- treatmentMeanRec
  result$controlSD <- controlSDRec
  result$treatmentSD <- treatmentSDRec
  result$timeLimit <- tempD1
  result$simulation <- simulationResult
  result$quantile_treatment <- quantile_treatment
  result$vpc_treatment <- rbind(vpc_control, vpc_treatment)
  return(result)
}
