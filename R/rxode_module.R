#' RxODE module
#' This script contains the separate function for the passing PKPD parameter
#' Only one compartment model for demo
#'
#' Author: Qinhao Wu
set.seed(32)
rxode2::rxSetSeed(32)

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
  
  cov <- c()
  for(i in 1:length(mod_settings$covariate$name)){
    cov[mod_settings$covariate$name[i]] <- mod_settings$covariate$normalization[i]
  }

  
  sim_p  <- rxSolve(mod, events = ev, params = c(mod_params$theta, cov), omega = mod_params$omega, sigma = mod_params$sigma)
  
  return(sim_p)
}

#' One-compartment model 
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

# currentNo is the dosing regimen number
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
  tempEC50 <- as.numeric(controlFlow$ecHist[[drugNo]]$value)/(90/(100-90))^(sqrt(1)) #Here is the original ec50 list
  # EC50 <- exp(mean(log(tempEC50)))
  
  EC50 <- median(tempEC50)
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
    qt <- quantile(sim_time$C_centr, prob = c(.025, .5, .975))
    quantile_concentration[i,2:4] <- c(qt[1], qt[2], qt[3])
    
    qt <- quantile(sim_time$auc, prob = c(.025, .5, .975))
    quantile_AUC[i,2:4] <- c(qt[1], qt[2], qt[3])

  }
  
  quantile_plasma <- cbind(quantile_concentration, Tissue = "Plasma")
  quantile_concentration <- cbind(quantile_concentration, site = "Total Plasma", EC50 = EC50)
  quantile_AUC <- cbind(quantile_AUC, site = "Total Plasma", EC50 = EC50)
  quantile_AUC <- quantile_AUC[is.finite(quantile_AUC$qt_50), ]
  
  #calculate the steady concentration time
  t0.5 <- log(2)*Vd/CL
  steadyTime <- ceiling(t0.5*5)+tempDelay*24 # steady state: 5 times t-half
print(steadyTime)
print(tempD1)
  if(steadyTime>=tempD1*24){
    steadyTime <- floor(tempD1*24-24)+tempDelay*24
  }
  minCon <- min(quantile_concentration$qt_025)
  maxCon <- max(quantile_concentration$qt_975)
  cmax <- max(quantile_concentration$qt_50[quantile_concentration$Time >= steadyTime])
  cmin <- min(quantile_concentration$qt_50[quantile_concentration$Time >= steadyTime])
  
  # check <- quantile_concentration[quantile_concentration$Time %in% c(steadyTime:(steadyTime+23)),]
  AUC_24 <- quantile_AUC$qt_50[quantile_AUC$Time >= steadyTime & quantile_AUC$Time < (steadyTime+23)]
  AUC_tau <- quantile_AUC$qt_50[quantile_AUC$Time >= steadyTime & quantile_AUC$Time < (steadyTime+tempII-1)]
  
  #calculating the AUC and Cmax Cmin etc.
  tempCMax <- c()
  tempCMin <- c()
  tempAUC24 <- c()
  tempAUCtau <- c()
  tempSite <- c()
  tempPK <- c()
  tissueParameter <- controlFlow$pkTissueTable[controlFlow$pkTissueTable$chembl_id %in% controlFlow$drugTable[[drugNo]]$chembl_id,]
  tissueParameter <- tissueParameter[tissueParameter$Tissue %in% tissueList,]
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
      
      tempCMax <- append(tempCMax, max(tempTissue$qt_50[tempTissue$Time >= steadyTime])) 
      tempCMin <- append(tempCMin, min(tempTissue$qt_50[tempTissue$Time >= steadyTime]))
      
      partAUC24 <- AUC_24*tissueParameter[tissueParameter$Tissue == unique(tempTissue$Tissue),]$Partition.coefficient
      partAUCtau <- AUC_tau*tissueParameter[tissueParameter$Tissue == unique(tempTissue$Tissue),]$Partition.coefficient
      tempAUC24 <- append(tempAUC24, (partAUC24[length(partAUC24)] - partAUC24[1]))
      tempAUCtau <- append(tempAUCtau, (partAUCtau[length(partAUCtau)] - partAUCtau[1]))
      
      tempSite <- append(tempSite, unique(tempTissue$Tissue))
    }
    if(!any(is.na(tempDF[[1]]))){
      tempPK[["Site"]] <- c("Plasma", tissueList)
      tempPK[["Cmin (mg/L)"]] <- append(cmin, tempCMin)
      tempPK[["Cmax (mg/L)"]] <- append(cmax, tempCMax)
      tempPK[["AUCss,24 (mg*h/L)"]] <- append((AUC_24[length(AUC_24)] - AUC_24[1]), tempAUC24) #dose*f/cl
      tempPK[["AUCss,tau (mg*h/L)"]] <- append((AUC_tau[length(AUC_tau)] - AUC_tau[1]), tempAUCtau)
    }else{
      tempPK[["Site"]] <- c("Plasma")
      tempPK[["Cmin (mg/L)"]] <- cmin
      tempPK[["Cmax (mg/L)"]] <- cmax
      tempPK[["AUCss,24 (mg*h/L)"]] <- (AUC_24[length(AUC_24)] - AUC_24[1]) #dose*f/cl
      tempPK[["AUCss,tau (mg*h/L)"]] <- (AUC_tau[length(AUC_tau)] - AUC_tau[1])
    }
  }else{
    tempPK[["Site"]] <- c("Plasma")
    tempPK[["Cmin (mg/L)"]] <- cmin
    tempPK[["Cmax (mg/L)"]] <- cmax
    tempPK[["AUCss,24 (mg*h/L)"]] <- (AUC_24[length(AUC_24)] - AUC_24[1]) #dose*f/cl
    tempPK[["AUCss,tau (mg*h/L)"]] <- (AUC_tau[length(AUC_tau)] - AUC_tau[1])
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