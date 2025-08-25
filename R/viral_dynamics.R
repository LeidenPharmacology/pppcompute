set.seed(32)
rxode2::rxSetSeed(32)

#' Viral Dynamic Model TCL
simulateTCLModel <- function(dose, vd, cl,fu=1, FBio = 1, ec50, omegaList = c(0.2^2, 0.2^2), T0, V0, DAY_init = 5){
  T0 <- T0
  V0 <- V0
  fu <- fu
  day_init<-DAY_init

  odePKPD <- "
      v = tv.Vc*exp(eta.Vc);
      cl =  tv.CL*exp(eta.CL);
      C_centr  = centr/v * fu;
      E   = (emax*C_centr^gamma)/(ec50^gamma+C_centr^gamma);

      beta = beta*exp(eta.b);
      delta = delta*exp(eta.d);
      rho = rho*exp(eta.r);

      d/dt(centr) = -(cl/v)*centr;
      d/dt(T)       = -beta*V*T;
      d/dt(I)       = beta*V*T - delta*I;
      d/dt(V)       = (1-E)*rho*I - c*V;

      d/dt(auc) = V;
      auc(0) = 0
    "

  Params <- c(
    tv.CL = cl/24,         # L/hr - L/day
    tv.Vc = vd,            # L
    fu = fu,
    beta = 10^(-7), #mL/hour/pfu - mL/day/pfu
    delta = 1, #/hour - /day
    rho = 100, #pfu/hour/cell - pfu/day/cell
    c = 1, # virus clearance; /hour - /day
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

  ev <- eventTable()
  ev$add.dosing(dose = dose$ld,start.time = dose$Delay1,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = 1)# loading dose
  ev$add.dosing(dose = dose$md,start.time = dose$Delay1+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = 1)
  ev$add.sampling(seq(0,(dose$D1)*24, by=0.5))
  # ev$add.sampling(seq(0,(25)*24, by=1))
  ev <- ev%>%et(id=1:100)

  sim_p  <- rxSolve(modPKPD, Params, ev, inits, omega=omega)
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
  dose$nbr1 <- floor((tempD1*24)%/%tempII)
  dose$ii1 <- tempII
  dose$Delay1 <- tempDelay
  
  # We need the drug selection based on the input$drugControl_no from the dosing UI
  drugNo <- controlFlow$treatmentRecord[[tempNo]]$drugSelect
  
  fu <- controlFlow$drugRecord[[drugNo]]$fu #free fragment
  FBio <- controlFlow$drugRecord[[drugNo]]$FBio
  Vd <- controlFlow$drugRecord[[drugNo]]$Vd    # L; only for DrugBank and also times kg or not
  CL <- controlFlow$drugRecord[[drugNo]]$CL   # L/hr
  
  if(controlFlow$drugRecord[[drugNo]]$modelSwitch == TRUE){
    Vd <- controlFlow$loadModel[[drugNo]]$mod_params$theta[["tv.Vc"]]   # L; only for DrugBank and also times kg or not
    CL <- controlFlow$loadModel[[drugNo]]$mod_params$theta[["tv.CL"]]   # L/hr
  }
  # MW <- controlFlow$queryTable[controlFlow$queryTable$Name==controlFlow$drugRecord[[drugNo]]$drug,]$full_MW[1]
  tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  # EC50 <- exp(mean(log(tempEC50)))
  EC50 <- median(tempEC50)
  ecMin <- as.numeric(controlFlow$ecRecord[[drugNo]][1,]$from)
  ecMax <- as.numeric(controlFlow$ecRecord[[drugNo]][1,]$to)
  
  if(input$targetEC == 'EC50'){
    ecMin <- ecMin/(90/(100-90))^(sqrt(1))
    ecMax <- ecMax/(90/(100-90))^(sqrt(1))
  }
  #0807: add a new ifelse for switching viral dynamics model for a selected drug and selected virus 
  # The condition is based on nirmatrelvir with SARS-CoV-2
  if(input$pdViralDynamicSelection == "Default"){
    pk_data <- simulateTCLModel(dose = dose,
                                vd = Vd,
                                cl = CL,
                                fu = fu,
                                FBio = FBio,
                                ec50 = EC50,
                                # omegaList = controlFlow$omega[[drugNo]],
                                T0 = input$cellNumber, V0 = input$viralLoad, DAY_init = tempDelay)
  }else{
    # 0807: The EC50 input is set back to median of EC50
    pk_data <- simulateClinicalTrialControl(dose, Vd, CL,fu=fu, FBio = FBio, ec50 = EC50, 100,T0 = input$cellNumber, V0 = input$viralLoad) 
  }
  
  time_points <- unique(pk_data$time)
  #concentration and effect quantile df
  # quantile_effect <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  quantile_virus <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  quantile_concentration <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  quantile_AUC <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  
  for(i in 1:length(time_points)){
    time_i <- time_points[i]
    sim_time <- pk_data[pk_data$time==time_i,] %>% na.omit
    qt <- quantile(sim_time$C_centr, prob = c(.025, .5, .975))
    quantile_concentration[i,2:4] <- c(qt[1], qt[2], qt[3])
    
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
    quantile_virus[i,2:4] <- c(qt[1], qt[2], qt[3])
    
    qt <- quantile(sim_time$auc, prob = c(.025, .5, .975))
    quantile_AUC[i,2:4] <- c(qt[1], qt[2], qt[3])
  }
  # quantile_effect <- cbind(quantile_effect, site = "Total Plasma", EC50 = EC50)
  quantile_concentration <- cbind(quantile_concentration, site = "Total Plasma", EC50 = EC50)
  quantile_virus <- cbind(quantile_virus, site = "Total Plasma", EC50 = EC50)
  quantile_virus <- quantile_virus[is.finite(quantile_virus$qt_50), ]
  
  quantile_AUC <- cbind(quantile_AUC, site = "Total Plasma", EC50 = EC50)
  quantile_AUC <- quantile_AUC[is.finite(quantile_AUC$qt_50), ]
  
  #calculate the steady concentration time
  t0.5 <- log(2)*Vd/CL
  steadyTime <- ceiling(t0.5*5) # steady state: 5 times t-half
  if(steadyTime>=tempD1*24){
    steadyTime <- floor(tempD1*24-24)
  }
  # # check <- quantile_concentration[quantile_concentration$Time %in% c(steadyTime:(steadyTime+23)),]
  # AUC_24 <- quantile_AUC$qt_50[quantile_AUC$Time %in% c(steadyTime:(steadyTime+23))]
  # AUC_tau <- quantile_AUC$qt_50[quantile_AUC$Time %in% c(steadyTime:(steadyTime+tempII-1))]
  
  maxV <- quantile_virus[quantile_virus$qt_50 == max(quantile_virus$qt_50), ]
  maxlogV <- quantile_virus[quantile_virus$qt_50 <= max(quantile_virus$qt_50)/10, ] #log10 difference
  maxlogV <- maxlogV[maxlogV$Time>=maxV$Time,] #sanity check the max log drop time point is not the growing part
  
  # 06/07: add the tissue of the viral dyanmics
  
  tempTab <- c()
  tempTab[['Ts,mean (hour)']] <- (calVLThreshold(quantile_virus, threshold = input$thresholdVirus, column = "qt_50"))
  tempTab[['Ts,min (hour)']] <- (calVLThreshold(quantile_virus, threshold = input$thresholdVirus, column = "qt_025"))
  tempTab[['Ts,max (hour)']] <- (calVLThreshold(quantile_virus, threshold = input$thresholdVirus, column = "qt_975"))
  tempTab[['1-log drop (hour)']] <- maxlogV$Time[1] - maxV$Time
  
  maxV25 <- quantile_virus[quantile_virus$qt_025 == max(quantile_virus$qt_025), ]
  maxlogV25 <- quantile_virus[quantile_virus$qt_025 <= max(quantile_virus$qt_025)/10, ] #log10 difference
  maxlogV25 <- maxlogV25[maxlogV25$Time>=maxV25$Time,] #sanity check the max log drop time point is not the growing part
  maxV975 <- quantile_virus[quantile_virus$qt_975 == max(quantile_virus$qt_975), ]
  maxlogV975 <- quantile_virus[quantile_virus$qt_975 <= max(quantile_virus$qt_975)/10, ] #log10 difference
  maxlogV975 <- maxlogV975[maxlogV975$Time>=maxV975$Time,] #sanity check the max log drop time point is not the growing part
  tempTab[['95%-ile']] <- paste0("(",format(maxlogV25$Time[1] - maxV25$Time, nsmall = 2),
                                 ", ",format(maxlogV975$Time[1] - maxV975$Time, nsmall = 2),")")
  
  tempAUC <- c()
  # tempAUC[["AUCss,24 (mg*h/L)"]] <- append((AUC_24[length(AUC_24)] - AUC_24[1]), tempAUC24) #dose*f/cl
  # tempAUC[["AUCss,tau (mg*h/L)"]] <- append((AUC_tau[length(AUC_tau)] - AUC_tau[1]), tempAUCtau)
  # tempAUC[["AUCss,24 (mg*h/L)"]] <- (AUC_24[length(AUC_24)] - AUC_24[1]) #dose*f/cl
  # tempAUC[["AUCss,tau (mg*h/L)"]] <- (AUC_tau[length(AUC_tau)] - AUC_tau[1])
  tempAUC <- quantile_AUC[length(quantile_AUC),]

  # quantile_virus$Time <- quantile_virus$Time/24.0
  
  results <- c()
  results$drugNo <- drugNo
  results$pk_data <- as_tibble(pk_data)
  results$concentration_qt <- quantile_concentration
  results$virus_qt <- quantile_virus
  results$ec50 <- EC50
  results$timeLimit <- tempD1
  results$ec90 <- EC50*(90/(100-90))^(sqrt(1)) #the function is prop = 90%, EC90 = (prop/(100-prop))^(sqrt(Hill))*EC50
  results$viralTable <- tempTab %>% as_tibble
  results$AUC <- tempAUC %>% as_tibble
  
  return(results)
}

calVLThreshold <- function(quantile_virus, threshold, column = "qt_50"){
  vlLast <- quantile_virus[quantile_virus[[column]] >threshold,]
  if(nrow(vlLast)!=0){
    return(vlLast$Time[nrow(vlLast)])
  }else{
    return(0)
  }

}


############################################# New Section for Clinical Trial #############################################
#' In-vivo Viral Dynamics: https://doi.org/10.1038/s41467-024-49458-9