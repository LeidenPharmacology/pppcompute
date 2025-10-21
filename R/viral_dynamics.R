set.seed(32)
rxode2::rxSetSeed(32)

#' Viral Dynamic Model TCL
simulateTCLModel <- function(dose, vd, cl,fu=1, FBio = 1, ka = ka, ec50, omegaList = c(0.2^2, 0.2^2), T0, V0, DAY_init = 5,ar="IV",N=100){
  T0 <- T0
  V0 <- V0
  fu <- fu
  day_init<-DAY_init

  odePKPD <- paste(oneCompartment, tclModel)

  Params <- c(
    tv.CL = cl/24,         # L/hr - L/day
    tv.Vc = vd,            # L
    fu = fu,
    FBio = FBio,
    Ka = ka,
    beta = 10^(-7)/24, #mL/hour/pfu - mL/day/pfu
    delta = 1/24, #/hour - /day
    rho = 100/24, #pfu/hour/cell - pfu/day/cell
    c = 1/24, # virus clearance; /hour - /day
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
simulateTCLReferenceModel <- function(dose, ec50, T0, V0, mod_meta, mod_settings, mod_unit, mod_params, mod, ar = "IV", N=100){
  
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
  ev <- ev%>%et(id=1:N)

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
  
  sim_p  <- rxSolve(mod, events = ev, params = c(mod_params$theta, cov, Params),inits = inits, omega = omega, sigma = mod_params$sigma)
  
  return(sim_p)
}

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
  tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  print(drugNo)
  print(tempEC50)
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
  # time_points <- unique(pk_data$time)
  # time_points <- time_points[time_points < dose$D1*24]
  # #concentration and effect quantile df
  # # quantile_effect <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  # quantile_virus <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  # quantile_concentration <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  # quantile_AUC <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  # 
  # for(i in 1:length(time_points)){
  #   time_i <- time_points[i]
  #   sim_time <- pk_data[pk_data$time==time_i,] %>% na.omit
  #   qt <- quantile(sim_time$C_centr, prob = c(.025, .5, .975))
  #   quantile_concentration[i,2:4] <- c(qt[1], qt[2], qt[3])
  #   
  #   qt <- quantile(sim_time$V, prob = c(.025, .5, .975))
  #   if(qt[1]< 20){
  #     qt[1] <- 20
  #   }
  #   if(qt[2]< 20){
  #     qt[2] <- 20
  #   }
  #   if(qt[3]< 20){
  #     qt[3] <- 20
  #   }
  #   quantile_virus[i,2:4] <- c(qt[1], qt[2], qt[3])
  #   
  #   qt <- quantile(sim_time$auc, prob = c(.025, .5, .975))
  #   quantile_AUC[i,2:4] <- c(qt[1], qt[2], qt[3])
  # }
  quantile_concentration <- pk_data%>%
    group_by(Time) %>% # Calculate everything per time
    summarize(
      qt_50  = pmax(median(C_centr), 20),          # ensure minimum value is 20
      qt_025 = pmax(quantile(C_centr, 0.025), 20),  # ensure minimum value is 20
      qt_975 = pmax(quantile(C_centr, 0.975), 20)   # ensure minimum value is 20
    )
  quantile_AUC <- pk_data%>%
    group_by(Time) %>% # Calculate everything per time
    summarize(
      qt_50  = pmax(median(auc), 20),          # ensure minimum value is 20
      qt_025 = pmax(quantile(auc, 0.025), 20),  # ensure minimum value is 20
      qt_975 = pmax(quantile(auc, 0.975), 20)   # ensure minimum value is 20
    )
  quantile_virus <- pk_data%>%
    group_by(Time) %>% # Calculate everything per time
    summarize(
      qt_50  = pmax(median(V), 20),          # ensure minimum value is 20
      qt_025 = pmax(quantile(V, 0.025), 20),  # ensure minimum value is 20
      qt_975 = pmax(quantile(V, 0.975), 20)   # ensure minimum value is 20
    )
  #control group qt
  tempControl <- pk_con %>%
    group_by(Time) %>% # Calculate everything per time
    summarize(
      qt_50  = pmax(median(V), 20),          # ensure minimum value is 20
      qt_025 = pmax(quantile(V, 0.025), 20),  # ensure minimum value is 20
      qt_975 = pmax(quantile(V, 0.975), 20)   # ensure minimum value is 20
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

calVLThreshold <- function(quantile_virus, threshold, column = "qt_50"){
  vlLast <- quantile_virus[quantile_virus[[column]] >threshold,]
  print(vlLast)
  if(nrow(vlLast)!=0){
    return(vlLast$Time[nrow(vlLast)])
  }else{
    return(0)
  }

}


############################################# New Section for Clinical Trial #############################################
#' In-vivo Viral Dynamics: https://doi.org/10.1038/s41467-024-49458-9