#' RxODE module
#' Here is the separate function for the passing PKPD parameter
#' Only one compartment model for demo
#'
#' Author: Qinhao Wu
set.seed(32)
rxSetSeed(32)

simulateReferenceModel <- function(dose, modelSelection){

  modName <- paste0("./mod_", modelSelection,".R")
  if(modName!="./mod_.R"){
    source(modName)
  }else{
    return(NA)
  }
  
  ev <- eventTable()
  ev$add.dosing(dose = dose$ld,start.time = 0,nbr.doses = 1,dosing.to = "centr")# loading dose
  ev$add.dosing(dose = dose$md,start.time = 0+dose$ii1,nbr.doses = dose$nbr1,dosing.interval = dose$ii1,dosing.to = "centr")
  ev$add.sampling(seq(0,(dose$D1)*24, 1))
  ev <- ev%>%et(id=1:100)
  
  sim_p  <- rxSolve(object = mod, events = ev, params = mod_params$theta, omega = mod_params$omega, sigma = mod_params$sigma)
  
  return(sim_p)
}

#' One-compartment model 
simulateCoreOneCompartment <- function(dose, vd, cl,fu=1, FBio = 1, ec50, omegaList){
  
  mod <- RxODE({
    Vc <- tv.Vc*exp(eta.Vc)
    C_centr <- centr/Vc * fu
    CL <-  tv.CL*exp(eta.CL) ## This is coded as a variable in the model
    d/dt(depot) <- -Ka*depot
    d/dt(centr) <- Ka*depot - CL*C_centr
    d/dt(eff)   <- Kin - Kout*(1-C_centr/(EC50+C_centr))*eff
    d/dt(auc)   <- C_centr; #adding AUC into the rxode
    auc(0) <- 0
    eff(0) <- 0
    effDrug <- C_centr/(EC50+C_centr)
  })
  
  # ev <- et(amountUnits="mg", timeUnits="hours") %>%
  #   et(amt=dose$amount, addl = dose$nbr1, ii = dose$ii1, dosing.to="centr") %>%
  #   et(0,day_total, length.out=100)%>%
  #   et(id=1:100)
  ev <- eventTable()
  # print(paste("Duration", dose$D1))
  ev$add.dosing(dose = dose$ld,start.time = 0,nbr.doses = 1,dosing.to = "centr")# loading dose
  ev$add.dosing(dose = dose$md,start.time = 0+dose$ii1,nbr.doses = dose$nbr1-1,dosing.interval = dose$ii1,dosing.to = "centr")
  ev$add.sampling(seq(0,(dose$D1)*24, by=1))
  ev <- ev%>%et(id=1:100) 
  # print(ev)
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

pkpdSimulationDynamic <- function(input, output, controlFlow, currentNo){
  dose <- c()
  tempNo <- currentNo
  # print(tempNo)
  dose$ld <- input$bw*input[[paste0("init1_1_", tempNo)]]#loading dose
  dose$md <- input$bw*input[[paste0("amt1_1_", tempNo)]]  # mg #maintenance dose
  
  tempD1 <- input[[paste0("D1_", tempNo)]]
  tempII <- input[[paste0("ii1_", tempNo)]]
  
  dose$D1 <- max(tempD1,tempII/24)
  dose$nbr1 <- (tempD1*24)%/%tempII
  # print(paste("Dosing Number", dose$nbr1))
  dose$ii1 <- tempII
  fu <- 1-input$proteinBinding/100 #free fragment
  FBio <- input$FBio/100
  Vd <- input$vdss* (input$bw/70)     # L; only for DrugBank and also times kg or not
  CL <- input$cl  * (input$bw/70)^0.75   # L/hr
  a <- controlFlow$queryTable
  MW <- a[a$Name==input$drugNameInput,]$full_MW[1]
  EC50 <- as.numeric(input$ec50)*MW/1e3/1e3 #nMol * g/mol/1e3 = micrograms(mug) / 1e3 = milligram(mg)
  ecMin <- as.numeric(controlFlow$ecRecord[1,]$from)
  ecMax <- as.numeric(controlFlow$ecRecord[1,]$to)
  
  if(is.null(input$modelSelection)){
    pk_data <- simulateCoreOneCompartment(dose = dose,
                                          vd = Vd,
                                          cl = CL,
                                          fu = fu,
                                          FBio = FBio,
                                          ec50 = EC50,
                                          omegaList = controlFlow$omega)
  }else{
    pk_data <- simulateReferenceModel(dose = dose, 
                                      modelSelection = input$modelSelection)
  }
  
  # print(head(pk_data$C_centr))
  time_points <- unique(pk_data$time)
  #concentration and effect quantile df
  quantile_effect <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  quantile_AUC <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  quantile_concentration <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
  
  for(i in 1:length(time_points)){
    time_i <- time_points[i]
    sim_time <- pk_data[pk_data$time==time_i,]
    qt <- quantile(sim_time$C_centr, prob = c(.025, .5, .975))
    quantile_concentration[i,2:4] <- c(qt[1], qt[2], qt[3])
    
    qt <- quantile(sim_time$auc, prob = c(.025, .5, .975))
    quantile_AUC[i,2:4] <- c(qt[1], qt[2], qt[3])
    
    qt <- quantile(sim_time$effDrug, prob = c(.025, .5, .975))
    quantile_effect[i,2:4] <- c(qt[1], qt[2], qt[3])
  }
  quantile_effect <- cbind(quantile_effect, site = "Total Plasma", EC50 = EC50)
  quantile_concentration <- cbind(quantile_concentration, site = "Total Plasma", EC50 = EC50)
  quantile_AUC <- cbind(quantile_AUC, site = "Total Plasma", EC50 = EC50)
  
  #calculate the steady concentration time
  t0.5 <- 0.693*Vd/CL
  steadyTime <- t0.5*7
  if(steadyTime>=tempD1*24){
    steadyTime <- tempD1*24-24
  }
  
  results <- c()
  results$pk_data <- as_tibble(pk_data)
  results$concentration_qt <- quantile_concentration
  results$effect_qt <- quantile_effect
  results$auc_qt <- quantile_AUC
  results$ec50 <- EC50
  results$ec90 <- EC50*(90/(100-90))^(sqrt(1)) #the function is prop = 90%, EC90 = (prop/(100-prop))^(sqrt(Hill))*EC50
  results$pta90 <- summarisePTA(results$pk_data, results$ec90,ptaTh = c(0.5))
  results$pta90Steady <- summarisePTA(results$pk_data, results$ec90, ptaTh = c(0.5),
                                      tau = steadyTime, steadyStay = TRUE)
  results$ptaMinMax <- summarisePTA(results$pk_data, c(ecMin, ecMax), ptaTh = c(0.5),
                                    tau = steadyTime, steadyStay = TRUE, exactEC = TRUE)
  # results$auc <- summarisePTA(results$auc_qt, results$ec90)
  return(results)
}

# pkpdSimulation <- function(input, output, controlFlow, rv){
#   dose <- c()
#   # print(rv$keep_track)
#   tempNo <- rv$keep_track
#   
#   dose$ld <- input$bw*input[[paste0("init1_1_", tempNo)]]#loading dose
#   dose$md <- input$bw*input[[paste0("amt1_1_", tempNo)]]  # mg #maintenance dose
#   
#   tempD1 <- input[[paste0("D1_", tempNo)]]
#   tempII <- input[[paste0("ii1_", tempNo)]]
#   
#   dose$D1 <- max(tempD1,tempII/24)
#   dose$nbr1 <- (tempD1*24)%/%tempII
#   dose$ii1 <- tempII
#   fu <- 1-input$proteinBinding/100 #free fragment
#   FBio <- input$FBio/100
#   Vd <- input$vdss* (input$bw/70)     # L; only for DrugBank and also times kg or not
#   CL <- input$cl  * (input$bw/70)^0.75   # L/hr
#   a <- controlFlow$queryTable
#   MW <- a[a$Name==input$drugNameInput,]$full_MW[1]
#   EC50 <- as.numeric(input$ec50)*MW/1e3/1e3 #nMol * g/mol/1e3 = micrograms(mug) / 1e3 = milligram(mg)
#   ecMin <- as.numeric(controlFlow$ecRecord[1,]$from)
#   ecMax <- as.numeric(controlFlow$ecRecord[1,]$to)
#   
#   if(is.null(input$modelSelection)){
#     pk_data <- simulateCoreOneCompartment(dose = dose,
#                                           vd = Vd,
#                                           cl = CL,
#                                           fu = fu,
#                                           FBio = FBio,
#                                           ec50 = EC50,
#                                           day_total = input$D2_1,
#                                           omegaList = controlFlow$omega)
#   }else{
#     pk_data <- simulateReferenceModel(dose = dose, 
#                                       modelSelection = input$modelSelection)
#   }
#   
#   # print(head(pk_data$auc))
#   time_points <- unique(pk_data$time)
#   #concentration and effect quantile df
#   quantile_effect <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
#   quantile_AUC <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
#   quantile_concentration <- data.frame(Time = time_points, qt_025=NA, qt_50=NA, qt_975=NA)
#   
#   for(i in 1:length(time_points)){
#     time_i <- time_points[i]
#     sim_time <- pk_data[pk_data$time==time_i,]
#     qt <- quantile(sim_time$C_centr, prob = c(.025, .5, .975))
#     quantile_concentration[i,2:4] <- c(qt[1], qt[2], qt[3])
#     
#     qt <- quantile(sim_time$auc, prob = c(.025, .5, .975))
#     quantile_AUC[i,2:4] <- c(qt[1], qt[2], qt[3])
#     
#     qt <- quantile(sim_time$effDrug, prob = c(.025, .5, .975))
#     quantile_effect[i,2:4] <- c(qt[1], qt[2], qt[3])
#   }
#   quantile_effect <- cbind(quantile_effect, site = "Total Plasma", EC50 = EC50)
#   quantile_concentration <- cbind(quantile_concentration, site = "Total Plasma", EC50 = EC50)
#   quantile_AUC <- cbind(quantile_AUC, site = "Total Plasma", EC50 = EC50)
#   
#   #calculate the steady concentration time
#   t0.5 <- 0.693*Vd/CL
#   steadyTime <- t0.5*7
#   if(steadyTime>=tempD1*24){
#     steadyTime <- tempD1*24-24
#   }
#   
#   results <- c()
#   results$pk_data <- as_tibble(pk_data)
#   results$concentration_qt <- quantile_concentration
#   results$effect_qt <- quantile_effect
#   results$auc_qt <- quantile_AUC
#   results$ec50 <- EC50
#   results$ec90 <- EC50*(90/(100-90))^(sqrt(1)) #the function is prop = 90%, EC90 = (prop/(100-prop))^(sqrt(Hill))*EC50
#   results$pta90 <- summarisePTA(results$pk_data, results$ec90,ptaTh = c(0.5))
#   results$pta90Steady <- summarisePTA(results$pk_data, results$ec90, ptaTh = c(0.5),
#                                       tau = steadyTime, steadyStay = TRUE)
#   results$ptaMinMax <- summarisePTA(results$pk_data, c(ecMin, ecMax), ptaTh = c(0.5),
#                                     tau = steadyTime, steadyStay = TRUE, exactEC = TRUE)
#   # results$auc <- summarisePTA(results$auc_qt, results$ec90)
#   return(results)
# }

#' get the input from the results, individual PTA
#' @param pkData the input list of drug concentration
#' @param threshold the input PTA threshold, such as EC50
#' @return percentage of the time over threshold
calPTA <- function(pkData, threshold){
  numOver <- length(pkData[pkData >= threshold])
  return(numOver/length(pkData))
}


summarisePTA <- function(pk_data, ec, ptaTh = c(0.5,0.7,0.9), tau = 24, steadyStay = FALSE, exactEC = FALSE){
  
  result <- c()
  
  
  if(steadyStay){
    #the PTA in the steady phase
    for(j in 1:length(ptaTh)){
      thList <- c(0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2)*ec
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
      quantile_PTA$Threshold <- "50% fT ≥ EC90"
      result <- rbind(result, quantile_PTA)
    }
    
  }else{
    #the PTA in the first 24 hours
    for(j in 1:length(ptaTh)){
      thList <- c(0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2)*ec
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
      quantile_PTA$Threshold <- "50% fT ≥ EC90"
      result <- rbind(result, quantile_PTA)
    }
  }
  
  return(result)
}

