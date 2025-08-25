# The script for Clinical Trial Design
set.seed(32)
rxode2::rxSetSeed(32)

#' Viral Dynamic Model TCL in vivo - Control Group - SARS-CoV-2
#' Publication: Esmaeili et al. - 2024 - A unifying model to explain frequent SARS-CoV-2
simulateClinicalTrialControl <- function(dose, vd, cl,fu=1, FBio = 1, ec50, N, omegaList = c(0.2^2, 0.2^2), 
                                         T0 = 1e7, V0 = 3000){
  T0 <- T0
  V0 <- V0
  fu <- fu
  # day_init <- dose$Delay
  day_init<-dose$Delay1
  
  odePKPD <- "
    
    v = v*exp(eta.Vc);
    cl = cl*exp(eta.CL);
    
    beta = beta*exp(eta.b);
    delta = delta*exp(eta.d);
    rho = rho*exp(eta.r);
    
    Cp  = central/v;
    Cpu = Cp*Cpu;
    E   = (emax*Cpu^hill)/(ec50^hill+Cpu^hill);
    d/dt(central) = -(cl/v)*central;
    
    if (time < 15.9){
      flag <- 0
    } else {
      flag <- 1
    }
    
    d/dt(S)  = -beta*S*V - psi*Ip*S + rho*R;
    d/dt(R)  = psi*Ip*S - rho*R;
    d/dt(Ie) = beta*S*V - kappa*Ie;
    d/dt(Ip) = kappa*Ie - delta*Ip - flag*m*Ip;
    d/dt(V)  = (1-E)*pi*Ip - c*V;
    d/dt(auc)   <- V
    auc(0) = 0
    
    "

  Params <- c(
    ka   = 9.98,
    k_PL = 1.58,
    k_LP = 1.22,
    k_CL = 4.96,
    V_P  = 41743, # mL
    cl = cl*1000/24,         # mL/d: PMCID: PMC8308800  PMID: 34358081
    v = vd*1000,            # mL: PMCID: PMC8308800  PMID: 34358081
    Cpu = fu,                # 69% protein-binding
    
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
    ec50 = ec50/10^3,
    hill  = 3.16
  )

  omega <- diag(5)
  # diag(omega) <- c(omegaList, 0.1^2,0.1^2,0.209^2)
  diag(omega) <- c(omegaList, 0.047^2,0.565^2,0.972^2) # from Xuanlin
  dimnames(omega) <- list(NULL,c("eta.Vc","eta.CL","eta.b","eta.d","eta.r"))
  
  IC <- c(0,T0,0,0,0,V0, 0)
  
  modPKPD <- rxode2(model = odePKPD)
  
  ev <- eventTable()
  ev$add.dosing(dose = dose$ld,start.time = day_init,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = 1)# loading dose
  ev$add.dosing(dose = dose$md,start.time = day_init+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = 1)
  ev$add.sampling(seq(0,(dose$D1)*24, by=1))
  ev <- ev%>%et(id=1:N)
  
  sim_p  <- rxSolve(modPKPD, Params, ev, IC, omega=omega)
  return(sim_p)
}


# Main function to start the clinical trial simulation for sample size 
simClinicalTrial <- function(input, output, controlFlow, currentNo = 1){
  # Treatment Group
  dose <- c()
  tempNo <- currentNo
  # dose$ld <- input$bw*input[[paste0("init1_1_", tempNo)]]#loading dose
  # dose$md <- input$bw*input[[paste0("amt1_1_", tempNo)]]  # mg #maintenance dose
  if(!input[[paste0("doseControl_", tempNo)]]){
    dose$ld <- input[[paste0("init1_1_", tempNo)]]#loading dose
    dose$md <- input[[paste0("amt1_1_", tempNo)]]  # mg #maintenance dose
  }else{
    dose$ld <- input$bw*input[[paste0("init1_1_", tempNo)]]#loading dose
    dose$md <- input$bw*input[[paste0("amt1_1_", tempNo)]]  # mg #maintenance dose
  }
  
  tempD1 <- input[[paste0("D1_", tempNo)]]+input[[paste0("Delay1_", tempNo)]] # increase the whole duration, to coop the delay window
  tempII <- input[[paste0("ii1_", tempNo)]]
  tempDelay <- input[[paste0("Delay1_", tempNo)]]
  
  dose$D1 <- max(tempD1,floor(tempII/24))
  dose$nbr1 <- floor((tempD1*24)%/%tempII)
  dose$ii1 <- tempII
  dose$Delay1 <- tempDelay
  
  # Control Group
  doseControl <- dose
  doseControl$ld <- 0
  doseControl$md <- 0
  
  # We need the drug selection based on the input$drugControl_no from the dosing UI
  drugNo <- as.numeric(readr::parse_number(input[[paste0("drugControl_", tempNo)]]))
  # input[["proteinBinding", drugNo]]
  fu <- 1-input[[paste0("proteinBinding", drugNo)]]/100 #free fragment
  FBio <- input[[paste0("FBio", drugNo)]]/100
  Vd <- input[[paste0("vdss", drugNo)]]* (input$bw/70)     # L; only for DrugBank and also times kg or not
  CL <- input[[paste0("cl", drugNo)]]  * (input$bw/70)^0.75   # L/hr
  a <- controlFlow$queryTable
  MW <- a[a$Name==input[[paste0("drugNameInput", drugNo)]],]$full_MW[1]
  tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  # EC50 <- exp(mean(log(tempEC50)))
  EC50 <- median(tempEC50)
  ecMin <- as.numeric(controlFlow$ecRecord[[drugNo]][1,]$from)
  ecMax <- as.numeric(controlFlow$ecRecord[[drugNo]][1,]$to)
  
  if(input$targetEC == 'EC50'){
    ecMin <- ecMin/(90/(100-90))^(sqrt(1))
    ecMax <- ecMax/(90/(100-90))^(sqrt(1))
  }
  
  nProportion <- input$controlGroupCT/input$treatmentGroupCT #input the ratio between control and treatment group
  power <- input$powerCT/100.0
  N <- 50 # initial sample number
  prop <- 0.1   #initial power set to 0.1
  previousN <- 1 #initial historical sample number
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
  while (abs(prop-power)>= 1/nSim) { # 1-beta = power
    #record the previous simulated power
    previousProp <- prop
    
    simRecord <- rep(0,nSim)
    for(i in 1:nSim){
      set.seed(i)
      rxSetSeed(i)
      
      controlGroup <- suppressWarnings(
        simulateClinicalTrialControl(doseControl, Vd, CL,fu=fu, FBio = FBio, ec50 = EC50, N) 
      )
      treatmentGroup <- suppressWarnings(
        simulateClinicalTrialControl(dose, Vd, CL,fu=fu, FBio = FBio, ec50 = EC50, N/nProportion)
      )
      
      vg1 <- c()
      vg2 <- c()
      if(input$endpointCT == "AVL"){
        vg1 <- (controlGroup[controlGroup$time==dose$D1,]$V) #control group
        vg2 <- (treatmentGroup[treatmentGroup$time==dose$D1,]$V) #treatment group
        vg1 <- log10(vg1)
        vg2 <- log10(vg2)
      }
      if(input$endpointCT == "AUC"){
        vg1 <- (controlGroup[controlGroup$time==dose$D1,]$auc)-(controlGroup[controlGroup$time==dose$Delay1,]$auc) #control group
        vg2 <- (treatmentGroup[treatmentGroup$time==dose$D1,]$auc)-(treatmentGroup[treatmentGroup$time==dose$Delay1,]$auc) #treatment group
        vg1 <- log10(vg1)
        vg2 <- log10(vg2)
      }
      com <- switch(input$testSelectionCT,
                    "t" = t.test(vg1, vg2, alternative = "greater"),
                    "wilcox" = wilcox.test(vg1, vg2,alternative = "greater"),
                    stop("Invalid test type"))
      if(com$p.value < input$significanceCT){#alpha
        simRecord[i] <- 1
      } 
    }
    if(N==50){
      controlGroupRec <- controlGroup
      treatmentGroupRec <- treatmentGroup
      vg11 <- na.omit(vg1)
      vg22 <- na.omit(vg2)
      simRec <- cohen.d(vg22, vg11, pooled = TRUE, hedges.correction = FALSE) #comparing the treatment (vg2) to the control group (vg1)
      controlMeanRec <- mean(vg1, na.rm = TRUE)
      treatmentMeanRec <- mean(vg2, na.rm = TRUE)
      controlSDRec <- sd(vg1, na.rm = TRUE)
      treatmentSDRec <- sd(vg2, na.rm = TRUE)
    }
    prop <- sum(simRecord)/nSim # represent the detection power
    
    # If power larger than power, decrease the sample size 
    deltaN <- abs(N-previousN)/2
    if(deltaN < 1){
      deltaN = 1
    }
    update_modal_progress(progressDelta/nSim,text = paste0("Progress: ",progressDelta/nSim))
    progressDelta <- deltaN+progressDelta
    
    if(prop > power){
      newN <- N-deltaN
    }
    if(prop < power){
      newN <- N+deltaN
    }
    if((previousProp < power && prop>power) && deltaN==1){ #force the loop stops when deltaN is 1 and the power is fluctuated from lower than power to higher.
      break
    }
    cat(paste(N," power", prop, " deltaN", deltaN, "\n"))
    
    previousN <- (N)
    N <- ceiling(newN)
    #set up a minimum number
    if(N < 3){ #break the loop when the N is lower than the lower bound of sample size
      break
    }
  }
  
  time_points <- unique(controlGroupRec$time)
  quantile_control <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA, init = -1)
  quantile_treatment <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA, init = currentNo)
  for(i in 1:length(time_points)){
    time_i <- time_points[i]
    sim_time <- controlGroupRec[controlGroupRec$time==time_i,] %>% na.omit
    qt <- quantile(sim_time$V, prob = c(.025, .5, .975))
    if(qt[1]< 20){# 20 is the LOD of qPCR
      qt[1] <- 20
    }
    if(qt[2]< 20){
      qt[2] <- 20
    }
    if(qt[3]< 20){
      qt[3] <- 20
    }
    quantile_control[i,2:4] <- c(qt[1], qt[2], qt[3])
    
    sim_time <- treatmentGroupRec[treatmentGroupRec$time==time_i,] %>% na.omit
    qt <- quantile(sim_time$V, prob = c(.025, .5, .975))
    if(qt[1]< 20){
      qt[1] <- 20
    }
    if(qt[2]< 20){
      qt[2] <- 20
    }
    if(qt[3]< 20){
      qt[3] <- 20
    }
    quantile_treatment[i,2:4] <- c(qt[1], qt[2], qt[3])
    
  }
  simulationResult <- rbind(quantile_control, quantile_treatment)
  simulationResult$Time <- simulationResult$Time
  # simulationResult$init <- as.factor(simulationResult$init)
  
  result <- c()
  result$controlN <- ceiling(N)
  result$treatmentN <- ceiling(N/nProportion)
  result$effectSize <- simRec
  result$controlMean <- controlMeanRec
  result$treatmentMean <- treatmentMeanRec
  result$controlSD <- controlSDRec
  result$treatmentSD <- treatmentSDRec
  result$timeLimit <- tempD1
  result$simulation <- simulationResult
  result$quantile_treatment <- quantile_treatment
  return(result)
}


empiricalPower <- function(input, output, controlFlow, currentNo = 1){
  # Treatment Group
  dose <- c()
  tempNo <- currentNo
  # dose$ld <- input$bw*input[[paste0("init1_1_", tempNo)]]#loading dose
  # dose$md <- input$bw*input[[paste0("amt1_1_", tempNo)]]  # mg #maintenance dose
  if(!input[[paste0("doseControl_", tempNo)]]){
    dose$ld <- input[[paste0("init1_1_", tempNo)]]#loading dose
    dose$md <- input[[paste0("amt1_1_", tempNo)]]  # mg #maintenance dose
  }else{
    dose$ld <- input$bw*input[[paste0("init1_1_", tempNo)]]#loading dose
    dose$md <- input$bw*input[[paste0("amt1_1_", tempNo)]]  # mg #maintenance dose
  }
  
  tempD1 <- input[[paste0("D1_", tempNo)]]+input[[paste0("Delay1_", tempNo)]]
  tempII <- input[[paste0("ii1_", tempNo)]]
  tempDelay <- input[[paste0("Delay1_", tempNo)]]
  
  dose$D1 <- max(tempD1,floor(tempII/24))
  dose$nbr1 <- floor((tempD1*24)%/%tempII)
  dose$ii1 <- tempII
  dose$Delay1 <- tempDelay
  
  # Control Group
  doseControl <- dose
  doseControl$ld <- 0
  doseControl$md <- 0
  
  # We need the drug selection based on the input$drugControl_no from the dosing UI
  drugNo <- as.numeric(readr::parse_number(input[[paste0("drugControl_", tempNo)]]))
  # input[["proteinBinding", drugNo]]
  fu <- 1-input[[paste0("proteinBinding", drugNo)]]/100 #free fragment
  FBio <- input[[paste0("FBio", drugNo)]]/100
  Vd <- input[[paste0("vdss", drugNo)]]* (input$bw/70)     # L; only for DrugBank and also times kg or not
  CL <- input[[paste0("cl", drugNo)]]  * (input$bw/70)^0.75   # L/hr
  a <- controlFlow$queryTable
  MW <- a[a$Name==input[[paste0("drugNameInput", drugNo)]],]$full_MW[1]
  tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  # EC50 <- exp(mean(log(tempEC50)))
  EC50 <- median(tempEC50)
  ecMin <- as.numeric(controlFlow$ecRecord[[drugNo]][1,]$from)
  ecMax <- as.numeric(controlFlow$ecRecord[[drugNo]][1,]$to)
  
  # nProportion <- input$controlGroupCT/input$treatmentGroupCT #input the ratio between control and treatment group
  prop <- 0.1   #initial power set to 0.1
  previousN <- 1 #initial historical sample number
  previousProp <- 0.1 #initial historical power
  newN <- 100 #initial new sample number 
  nSim <- input$tolPower #initial simulation times. The tolerance is 1/nSim

  simRecord <- rep(0,nSim)
  for(i in 1:nSim){
    update_modal_progress(i/nSim, text = paste0("Simulation epoch: ",i,"/",nSim))
    set.seed(i)
    rxSetSeed(i)
    
    controlGroup <- suppressWarnings(
      simulateClinicalTrialControl(doseControl, Vd, CL,fu=fu, FBio = FBio, ec50 = EC50, input$controlGroupPower)
    )

    treatmentGroup <- suppressWarnings(
      simulateClinicalTrialControl(dose, Vd, CL,fu=fu, FBio = FBio, ec50 = EC50, input$treatmentGroupPower)
    )
    
    vg1 <- c()
    vg2 <- c()
    if(input$endpointPower == "AVL"){
      vg1 <- (controlGroup[controlGroup$time==dose$D1,]$V) #control group
      vg2 <- (treatmentGroup[treatmentGroup$time==dose$D1,]$V) #treatment group
      vg1 <- log10(vg1)
      vg2 <- log10(vg2)
    }
    if(input$endpointPower == "AUC"){
      vg1 <- (controlGroup[controlGroup$time==dose$D1,]$auc)-(controlGroup[controlGroup$time==dose$Delay1,]$auc) #control group
      vg2 <- (treatmentGroup[treatmentGroup$time==dose$D1,]$auc)-(treatmentGroup[treatmentGroup$time==dose$Delay1,]$auc) #treatment group
      vg1 <- log10(vg1)
      vg2 <- log10(vg2)
    }
    com <- switch(input$testSelectionPower,
                  "t" = t.test(vg1, vg2,alternative = "greater"),
                  "wilcox" = wilcox.test(vg1, vg2,alternative = "greater"),
                  stop("Invalid test type"))
    if(com$p.value < input$significancePower){#alpha
      simRecord[i] <- 1
    } 
  }
  prop <- sum(simRecord)/nSim # represent the detection power
  
  time_points <- unique(controlGroup$time)
  quantile_control <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA, init = -1)
  quantile_treatment <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA, init = currentNo)
  for(i in 1:length(time_points)){
    time_i <- time_points[i]
    sim_timeC <- controlGroup[controlGroup$time==time_i,] %>% na.omit
    qt <- quantile(sim_timeC$V, prob = c(.025, .5, .975))
    if(qt[1]< 20){ # 20 is the LOD of qPCR
      qt[1] <- 20
    }
    if(qt[2]< 20){
      qt[2] <- 20
    }
    if(qt[3]< 20){
      qt[3] <- 20
    }
    quantile_control[i,2:4] <- c(qt[1], qt[2], qt[3])
    
    sim_time <- treatmentGroup[treatmentGroup$time==time_i,] %>% na.omit
    qt <- quantile(sim_time$V, prob = c(.025, .5, .975))
    if(qt[1]< 20){
      qt[1] <- 20
    }
    if(qt[2]< 20){
      qt[2] <- 20
    }
    if(qt[3]< 20){
      qt[3] <- 20
    }
    quantile_treatment[i,2:4] <- c(qt[1], qt[2], qt[3])
    
  }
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
  result$power <- prop
  result$effectSize <- simRec
  result$controlMean <- controlMeanRec
  result$treatmentMean <- treatmentMeanRec
  result$controlSD <- controlSDRec
  result$treatmentSD <- treatmentSDRec
  result$timeLimit <- tempD1
  result$simulation <- simulationResult
  result$quantile_treatment <- quantile_treatment
  return(result)
}
