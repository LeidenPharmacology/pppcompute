#' RxODE module
#' Here is the separate function for the passing PKPD parameter
#' Only one compartment model for demo
#'
#' Author: Qinhao Wu
set.seed(32)
rxSetSeed(32)

simulateReferenceModel <- function(dose, modelSelection){

  modName <- paste0("./Model/mod_", modelSelection,".R")
  
  if(modName!="./Model/mod_.R"){
    source(modName)
  }else{
    return(NA)
  }
  
  ev <- eventTable()
  ev$add.dosing(dose = dose$ld,start.time = 0,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = "centr")# loading dose
  if(dose$nbr1 > 1){
    ev$add.dosing(dose = dose$md,start.time = 0+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = "centr")
    
  }
  ev$add.sampling(seq(0,(dose$D1)*24, 0.5))
  ev <- ev%>%et(id=1:100)
  
  # Temporarily suppress error messages
  # sink(tempfile())  # Redirect output to a temporary file
  try({
    mod <- mod %>%
      model({
        d/dt(auc) <- C_centr
        auc(0) <- 0 # Initial condition for AUC
      }, append = TRUE)
  }, silent = TRUE)
  # sink()
  
  sim_p  <- rxSolve(object = mod, events = ev, params = mod_params$theta, omega = mod_params$omega, sigma = mod_params$sigma)
  
  return(sim_p)
}

#' One-compartment model 
simulateCoreOneCompartment <- function(dose, vd, cl,fu=1, FBio = 1, ec50, omegaList){
  mod <- RxODE({
    Vc <- tv.Vc*exp(eta.Vc)
    C_centr <- centr/Vc * fu
    CL <-  tv.CL*exp(eta.CL) ## This is coded as a variable in the model
    ke <- CL/Vc
    effDrug <- C_centr/(EC50+C_centr)
    
    d/dt(depot) <- -Ka*depot
    d/dt(centr) <- Ka*depot - ke*centr
    d/dt(eff)   <- Kin - Kout*(1-effDrug)*eff
    d/dt(auc)   <- C_centr #adding AUC into the rxode
    
    auc(0) <- 0
    eff(0) <- 0
    
  })
  
  t05 <- log(2)*vd/cl
  
  ev <- eventTable()
  ev$add.dosing(dose = dose$ld,start.time = 0,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = "centr")# loading dose
  if(dose$nbr1 > 1){
    ev$add.dosing(dose = dose$md,start.time = 0+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = "centr")
    
  }
  # ev$add.dosing(dose = dose$md,start.time = t05*7)
  ev$add.sampling(seq(0,(dose$D1)*24, by=0.5))
  ev <- ev%>%et(id=1:100) 
  
  par1 <- c(Ka = 1,
            tv.CL = cl,
            # between subject variability
            fu = fu,
            tv.Vc = vd,
            Kin = 1,
            Kout = 1,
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

#' One-compartment model 
#' @description This is the one-compartmental model of the tissue penetration based on the centre compartment, without interaction between selected sites. 
#' @param dose dosing regimen input containing loading dose, maintenance dose, duration and dosing interval.
#' @param vd value of volumn of distribution for the given drug
#' @param cl value of clearance for the given drug
#' @param fu value of protein binding for the given drug
#' @param FBio value of bioavailability for the given drug
#' @param ec50 value of median EC50 for the given virus and drug combination
#' @param omegaList iiv matrix of the vd and cl for the given drug
#' @param Fractions the fractional concentration for each site by the given drug, representing kpu
#' @param BW value of body weight
#' @param BP value of blood-plasma ratio for the given drug
simulateCoreTissue <- function(dose, vd, cl,fu=1, FBio = 1, ec50, omegaList, Fractions, BW, BP){
  mod <- RxODE({
    Vc <- tv.Vc*exp(eta.Vc)
    C_centr <- centr/Vc * fu
    CL <-  tv.CL*exp(eta.CL) ## This is coded as a variable in the model
    ke <- CL/Vc
    effDrug <- C_centr/(EC50+C_centr)
    
    d/dt(depot) <- -Ka*depot
    d/dt(centr) <- Ka*depot - ke*centr
    d/dt(eff)   <- Kin - Kout*(1-effDrug)*eff
    d/dt(auc)   <- C_centr #adding AUC into the rxode
    
    #Tissue
    d/dt(brain) <- Qbrain * (centr/Vc - brain/Vbrain/(Fbrain * fu)* BP)
    d/dt(liver) <- Qliver * (centr/Vc - liver/Vliver/(Fliver * fu)* BP)
    d/dt(lung) <- Qlung * (centr/Vc - lung/Vlung/(Flung * fu)* BP)
    d/dt(kidney) <- Qkidney * (centr/Vc - kidney/Vkidney/(Fkidney * fu)* BP) 
    
    auc(0) <- 0
    eff(0) <- 0
    brain(0) <- 0
    liver(0) <- 0
    lung(0) <- 0
    kidney(0) <- 0
  })
  
  t05 <- log(2)*vd/cl
  
  ev <- eventTable()
  ev$add.dosing(dose = dose$ld,start.time = 0,nbr.doses = 1,dosing.interval = dose$ii1,dosing.to = "centr")# loading dose
  if(dose$nbr1 > 1){
    ev$add.dosing(dose = dose$md,start.time = 0+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = "centr")
    
  }
  ev$add.sampling(seq(0,(dose$D1)*24, by=0.05))
  ev <- ev%>%et(id=1:100) 
  
  #Static variables based on a typical person
  Qc = 308.8  # Cardiac output  (L/h)
  Qlung     = 1        * Qc
  Qkidney   = 0.19     * Qc
  Qbrain    = 0.12     * Qc 
  Qliver    = 0.215385 * Qc
  
  Vliver   = 0.021    * BW
  Vlung    = 0.0076   * BW ##########!!!!!!!!!!!
  Vkidney  = 0.0044   * BW
  Vbrain   = 0.02     * BW
  
  par1 <- c(Ka = 1,
            tv.CL = cl,
            # between subject variability
            fu = fu,
            tv.Vc = vd,
            BP = BP,
            Kin = 1,
            Kout = 1,
            Qlung = Qlung,
            Qkidney = Qkidney,
            Qbrain = Qbrain,
            Qliver = Qliver,
            Vlung = Vlung,
            Vkidney = Vkidney,
            Vbrain = Vbrain,
            Vliver = Vliver,
            Fbrain = Fractions[3,'Partition.coefficient'],
            Fliver = Fractions[7,'Partition.coefficient'],
            Flung = Fractions[8,'Partition.coefficient'],
            Fkidney = Fractions[6,'Partition.coefficient'],
            EC50 = ec50)
  
  inits <- c(depot=0,
             centr=0,
             peri=0,
             effect=0,
             brain=0,
             liver=0,
             lung=0,
             kidney=0,
             auc = 0)
  
  omega <- diag(2)
  # diag(omega) <- c(0.4^2)
  diag(omega) <- omegaList
  dimnames(omega) <- list(NULL,c("eta.Vc","eta.CL"))
  
  sim_p  <- rxSolve(mod, par1, ev, inits, omega=omega)
  
  return(sim_p)
}

pkpdSimulationDynamic <- function(input, output, controlFlow, currentNo){
  dose <- c()
  tempNo <- currentNo
  if(!input[[paste0("doseControl_", tempNo)]]){
    dose$ld <- input[[paste0("init1_1_", tempNo)]]#loading dose
    dose$md <- input[[paste0("amt1_1_", tempNo)]]  # mg #maintenance dose
  }else{
    dose$ld <- input$bw*input[[paste0("init1_1_", tempNo)]]#loading dose
    dose$md <- input$bw*input[[paste0("amt1_1_", tempNo)]]  # mg #maintenance dose
  }
  
  tempD1 <- input[[paste0("D1_", tempNo)]]
  tempII <- input[[paste0("ii1_", tempNo)]]
  
  dose$D1 <- max(tempD1,floor(tempII/24))
  dose$nbr1 <- floor((tempD1*24)%/%tempII)
  dose$ii1 <- tempII
  fu <- 1-input$proteinBinding/100 #free fragment
  FBio <- input$FBio/100
  Vd <- input$vdss* (input$bw/70)     # L; only for DrugBank and also times kg or not
  CL <- input$cl  * (input$bw/70)^0.75   # L/hr
  a <- controlFlow$queryTable
  MW <- a[a$Name==input$drugNameInput,]$full_MW[1]
  tempEC50 <- as.numeric(controlFlow$ecHist$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  # EC50 <- exp(mean(log(tempEC50)))
  EC50 <- median(tempEC50)
  ecMin <- as.numeric(controlFlow$ecRecord[1,]$from)
  ecMax <- as.numeric(controlFlow$ecRecord[1,]$to)
  
  if(input$targetEC == 'EC50'){
    ecMin <- ecMin/(90/(100-90))^(sqrt(1))
    ecMax <- ecMax/(90/(100-90))^(sqrt(1))
  }
  
  tissueList <- input$tissueSelection
  tissueList <- tissueList[tissueList!="Plasma"] #tissue list exclude the plasma as it will be the total pk profile
  
  tissueParameter <- controlFlow$pkTissueTable[controlFlow$pkTissueTable$chembl_id %in% controlFlow$drugTable$chembl_id,]
  pk_data <- c()
  if(!isTruthy(input$modelSelection)){
    pk_data <- simulateCoreOneCompartment(dose = dose,vd = Vd,cl = CL,fu = fu,FBio = FBio,ec50 = EC50,omegaList = controlFlow$omega)
    if(length(tissueList)>0){
      pkParameter <- controlFlow$pkTable[controlFlow$pkTable$Name==input$drugNameInput,]
      if(nrow(tissueParameter)>0 && nrow(pkParameter)>0){
        pk_data <- simulateCoreTissue(dose = dose,vd = Vd,cl = CL,fu = fu,FBio = FBio,ec50 = EC50,omegaList = controlFlow$omega,
                                      Fractions = tissueParameter,BW = input$bw,BP = pkParameter$Rb[1])
      }
    }
  }else{
    pk_data <- simulateReferenceModel(dose = dose, 
                                      modelSelection = input$modelSelection)
  }
  
  time_points <- unique(pk_data$time)
  #concentration and effect quantile df
  quantile_AUC <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  quantile_concentration <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  
  #calculating Tissue concentration
  tissueParameter <- tissueParameter[tissueParameter$Tissue %in% tissueList,]
  tissueLen <- length(tissueList)
  quantile_tissue <- data.frame(Time = rep(time_points, length(tissueList)), qt_025=NA, qt_50=NA, qt_975=NA, Tissue = NA)
  for(i in 1:length(time_points)){
    time_i <- time_points[i]
    sim_time <- pk_data[pk_data$time==time_i,] %>% na.omit
    qt <- quantile(sim_time$C_centr, prob = c(.025, .5, .975))
    quantile_concentration[i,2:4] <- c(qt[1], qt[2], qt[3])
    
    qt <- quantile(sim_time$auc, prob = c(.025, .5, .975))
    quantile_AUC[i,2:4] <- c(qt[1], qt[2], qt[3])
    if(length(tissueList)>0){
      
      for(j in 1:nrow(tissueParameter)){
        qt <- quantile(sim_time[[tolower(tissueParameter$Tissue[j])]], prob = c(.025, .5, .975))
        # print(head(sim_time))
        quantile_tissue[(tissueLen*(i-1)+j),2:4] <- c(qt[1], qt[2], qt[3])
        quantile_tissue[(tissueLen*(i-1)+j),5] <- tissueParameter$Tissue[j]
      }
    }
  }
  print(head(quantile_tissue))
  
  quantile_plasma <- cbind(quantile_concentration, Tissue = "Plasma")
  quantile_concentration <- cbind(quantile_concentration, site = "Total Plasma", EC50 = EC50)
  quantile_AUC <- cbind(quantile_AUC, site = "Total Plasma", EC50 = EC50)
  quantile_AUC <- quantile_AUC[is.finite(quantile_AUC$qt_50), ]
  
  #calculate the steady concentration time
  t0.5 <- log(2)*Vd/CL
  steadyTime <- ceiling(t0.5*5) # steady state: 5 times t-half
  if(steadyTime>=tempD1*24){
    steadyTime <- floor(tempD1*24-24)
  }
  minCon <- min(quantile_concentration$qt_025)
  maxCon <- max(quantile_concentration$qt_975)
  cmax <- max(quantile_concentration$qt_50[quantile_concentration$Time %in% c(steadyTime:nrow(quantile_concentration))])
  cmin <- min(quantile_concentration$qt_50[quantile_concentration$Time %in% c(steadyTime:nrow(quantile_concentration))])
  
  # check <- quantile_concentration[quantile_concentration$Time %in% c(steadyTime:(steadyTime+23)),]
  AUC_24 <- quantile_AUC$qt_50[quantile_AUC$Time %in% c(steadyTime:(steadyTime+23))]
  AUC_tau <- quantile_AUC$qt_50[quantile_AUC$Time %in% c(steadyTime:(steadyTime+tempII-1))]
  
  #calculating the AUC and Cmax Cmin etc.
  tempCMax <- c()
  tempCMin <- c()
  tempAUC24 <- c()
  tempAUCtau <- c()
  tempSite <- c()
  if(length(tissueList)>0){
    
    tempDF <- quantile_tissue %>% group_by(Tissue) %>% group_split
    for(i in 1:length(tempDF)){
      tempTissue <- tempDF[[i]]
      if(i==1){
        print(tempTissue)
      }
      
      tempCMax <- append(tempCMax, max(tempTissue$qt_50[tempTissue$Time %in% c(steadyTime:nrow(tempTissue))])) 
      tempCMin <- append(tempCMin, min(tempTissue$qt_50[tempTissue$Time %in% c(steadyTime:nrow(tempTissue))]))
      
      partAUC24 <- AUC_24*tissueParameter[tissueParameter$Tissue == unique(tempTissue$Tissue),]$Partition.coefficient
      partAUCtau <- AUC_tau*tissueParameter[tissueParameter$Tissue == unique(tempTissue$Tissue),]$Partition.coefficient
      tempAUC24 <- append(tempAUC24, (partAUC24[length(partAUC24)] - partAUC24[1]))
      tempAUCtau <- append(tempAUCtau, (partAUCtau[length(partAUCtau)] - partAUCtau[1]))
      
      tempSite <- append(tempSite, unique(tempTissue$Tissue))
    }
  }
  tempPK <- c()
  tempPK[["Site"]] <- append("Plasma", tempSite)
  tempPK[["Cmin (mg/L)"]] <- append(cmin, tempCMin)
  tempPK[["Cmax (mg/L)"]] <- append(cmax, tempCMax)
  tempPK[["AUCss,24 (mg*h/L)"]] <- append((AUC_24[length(AUC_24)] - AUC_24[1]), tempAUC24) #dose*f/cl
  tempPK[["AUCss,tau (mg*h/L)"]] <- append((AUC_tau[length(AUC_tau)] - AUC_tau[1]), tempAUCtau)
  
  results <- c()
  results$pk_data <- as_tibble(pk_data)
  results$concentration_qt <- quantile_concentration
  results$tissue_qt <- NULL
  if(length(tissueList)>0){
    results$tissue_qt <- rbind(quantile_plasma, quantile_tissue)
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
  
  tempPta50 <- c()
  tempPta90 <- c()
  tempPtaMinMax <- c()
  if(length(tissueList)>0){
    tissueParameter <- controlFlow$pkTissueTable[controlFlow$pkTissueTable$chembl_id %in% controlFlow$drugTable$chembl_id,]
    tissueParameter <- tissueParameter[tissueParameter$Tissue %in% tissueList,]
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
      
      results$pta50Steady$Tissue <- "Plasma" 
      results$pta50Steady <- rbind(results$pta50Steady, tempPta50)
      results$pta90Steady$Tissue <- "Plasma" 
      results$pta90Steady <- rbind(results$pta90Steady, tempPta90)
      results$ptaMinMax$Tissue <- "Plasma" 
      results$ptaMinMax <- rbind(results$ptaMinMax, tempPtaMinMax)
    }
  }

  return(results)
}

#' get the input from the results, individual PTA
#' @param pkData the input list of drug concentration
#' @param threshold the input PTA threshold, such as EC50
#' @return percentage of the time over threshold
calPTA <- function(pkData, threshold){
  numOver <- length(pkData[pkData >= threshold])
  return(numOver/length(pkData))
}

#' calculate the AUC based on the offering 
calAUC <- function(pkData, interval = 1){
  a <- pkData
  
  sumAUC <- 0
  for(i in 1:(length(a)-1)){
    # if(a[i]<a[i+1]){
    #   sumAUC <- sumAUC+(a[i]+a[i])*interval/2
    # }else{
      sumAUC <- sumAUC+(a[i]+a[i+1])*interval/2
    # }
  }
  return(sumAUC)
}

summarisePTA <- function(pk_data, ec, ptaTh = c(0.5,0.7,0.9), tau = 24, steadyStay = FALSE, exactEC = FALSE, ecName = 'EC90'){
  
  result <- c()
  thList <- c(0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2)*ec
  
  if(steadyStay){
    #the PTA in the steady phase
    for(j in 1:length(ptaTh)){
      if(exactEC){
        thList <- c(ec)
      }
      indData <- pk_data %>% group_by(id) %>% group_split
      quantile_PTA <- data.frame(Concentration = thList, PTA = NA, Threshold = NA)
      
      tempInd <- matrix(0L, nrow = length(indData), ncol = length(thList))
      for(i in 1:length(indData)){
        tempIndSim <- indData[[i]]
        tempInd[i,] <- unlist(lapply(thList, function(x){calPTA(tempIndSim[tempIndSim$time>tau,]$C_centr, x)}))
      }
      
      tempInd <- ifelse(tempInd>=ptaTh[j], 1,0)
      tempPercentage <- colSums (tempInd, dims = 1)
      
      quantile_PTA$PTA <- tempPercentage/length(indData)*100 #to make it into percentage
      # quantile_PTA$Threshold <- as.factor(ptaTh[j]*100)
      quantile_PTA$Threshold <- paste0(ptaTh[1]*100, "% fT ≥ ", ecName)
      result <- rbind(result, quantile_PTA)
    }
    
  }else{
    #the PTA in the first 24 hours
    for(j in 1:length(ptaTh)){
      if(exactEC){
        thList <- c(ec)
      }
      indData <- pk_data %>% group_by(id) %>% group_split
      quantile_PTA <- data.frame(Concentration = thList, PTA = NA, Threshold = NA)
      
      tempInd <- matrix(0L, nrow = length(indData), ncol = length(thList))
      for(i in 1:length(indData)){
        tempIndSim <- indData[[i]]
        tempInd[i,] <- unlist(lapply(thList, function(x){calPTA(tempIndSim[tempIndSim$time<=tau,]$C_centr, x)}))
      }
      
      tempInd <- ifelse(tempInd>=ptaTh[j], 1,0)
      tempPercentage <- colSums (tempInd, dims = 1)
      
      quantile_PTA$PTA <- tempPercentage/length(indData)*100 #to make it into percentage
      # quantile_PTA$Threshold <- as.factor(ptaTh[j]*100)
      quantile_PTA$Threshold <- paste0(ptaTh[1]*100, "% fT ≥ ", ecName)
      result <- rbind(result, quantile_PTA)
    }
  }
  
  return(result)
}

#' get the input from the results, estimated EC from PTA
#' @param pkData the input list of drug concentration

#' @return percentage of the time over threshold
calEC <- function(thList, pta, indData, ptaTh, tau){
  
  
  tempInd <- matrix(0L, nrow = length(indData), ncol = length(thList))
  for(i in 1:length(indData)){
    tempIndSim <- indData[[i]]
    tempInd[i,] <- unlist(lapply(thList, function(x){calPTA(tempIndSim[tempIndSim$time>tau,]$C_centr, x)}))
  }
  
  tempInd <- ifelse(tempInd>=ptaTh, 1,0)
  tempPercentage <- colSums(tempInd, dims = 1)
  
  value <- tempPercentage/length(indData)*100 #to make it into percentage
  
  return(value-pta)
}
summarisePTA.Full.Check <- function(pk_data, ec, ptaTh = c(0.5,0.7,0.9), tau = 24, steadyStay = FALSE, exactEC = FALSE, ptaTarget = c(0.8,0.9,0.95,0.99)){
  result <- c()
  #the PTA in the steady phase
  for(j in 1:length(ptaTh)){
    
    if(exactEC){
      thList <- c(ec)
    }
    indData <- pk_data %>% group_by(id) %>% group_split
    for(k in 1:length(ptaTarget)){
      quantile_PTA <- data.frame(Concentration = NA, PTA = NA, Threshold = NA)
      
      tempSol <- uniroot(calEC, interval = c(0, 10)*ec, pta = ptaTarget[k], indData = indData, ptaTh = ptaTh[j], tau = tau)
      
      quantile_PTA$PTA <- ptaTarget[k]*100
      quantile_PTA$Concentration <- tempSol$root
      quantile_PTA$Threshold <- paste0(ptaTh[1]*100, "% fT ≥ EC90")
      result <- rbind(result, quantile_PTA)
    }
    
  }
  return(result)
}