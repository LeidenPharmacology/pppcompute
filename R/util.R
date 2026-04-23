# set up the QSPR
library(reticulate)

# It needs to be in a global environment setup
pyDetect <- FALSE
tryCatch({
  py_require(c("qsprpred==3.0.2", "ml2json==0.3.2"), python_version = "3.10.14")
  pyDetect <- length("pkpredict" %in% conda_list())>0 # This is for the checking of environment
  use_condaenv("pkpredict")
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
  calcpk <- import("calculate_pk")
}, error = function(e) {
  pyDetect <- FALSE
  return(NULL)  # return something safe
})


fmt<-function(x){format(x,nsmall = 2,scientific = FALSE)}

rltSummaryText <- function(input, tabNo){
  tempText <- HTML(paste("The dosing regimen includes:",
                         "<ul>",
                         "<li>Loading dose: ", isolate(input[[paste0("init1_1_", tabNo)]])*isolate(input$bw)," mg; 
                         Maintenance dose: ",isolate(input[[paste0("amt1_1_", tabNo)]])*isolate(input$bw)," mg;
                         Dosing interval: ", isolate(input[[paste0("ii1_", tabNo)]])," hours;
                         Treatment duration: ", isolate(input[[paste0("D1_", tabNo)]])," days;</li>",
                         "</ul>"))
  return(tempText)
}
# viral dynamics plot
viralDynamicsVisualise <- function(virusExtra, Threshold = 1e4, Unit = "Copies/mL", timeLimit){
  delayTime <- virusExtra$delayTime
  vp <- c()
  vp <- ggplot(data=virusExtra$virus_qt,aes(x=Time, color = group, fill = group))+
    geom_line(aes(y=qt_50), linetype=1, linewidth=1)+
    geom_ribbon(aes(ymin=qt_025, ymax=qt_975), alpha = 0.2, colour = NA)+
    scale_color_manual(name = "",labels = c("No Treatment", "Treatment"), values = c("#E69965","#11772D")) +
    scale_fill_manual(name = "",labels = c("No Treatment", "Treatment"), values = c("#E69965","#11772D")) +
    xlab("Time (day)")+
    xlim(0, timeLimit)+
    theme_bw()+
    scale_y_log10(labels = power_of_ten_labels)+
    theme(legend.position = "bottom",legend.title = element_text(size = 15),legend.text = element_text(size = 15))+
    theme(axis.title.x = element_text(face = 'bold', size = 17),
          axis.title.y = element_text(face = 'bold', size = 17),
          axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
          strip.text.y = element_text(face = 'bold', size = 15),
          strip.text.x = element_text(face = 'bold', size = 15))
  
  vp <- vp+geom_text(aes(x=timeLimit, y=unique(Threshold), label = "Reference"), colour = "black", vjust = 1,size = 5, nudge_y = 0.6,nudge_x = -0.8) +
    annotate("segment", x=0, xend=timeLimit, y=Threshold, yend=Threshold, linetype="dashed", linewidth=1)
  vp <- vp+geom_text(aes(y=timeLimit, x=unique(delayTime), label = "First Dose"), colour = "orange", hjust = 0, size = 5, nudge_x = 0.1) +
    geom_vline(xintercept = unique(delayTime), linetype = "dashed", linewidth = 1, colour = "orange")
  vp <- vp+ ylab(paste0("Viral Load (", Unit,")"))
  return(vp)
}

viralCTVisualise <- function(virusExtra, Threshold = 1e4, Unit = "Copies/mL", timeLimit){
  vp <- c()
  vp <- ggplot(data=virusExtra,aes(x=time, color = init, fill = init))+
    geom_line(aes(y=mean_50),linetype=1, linewidth=1)+
    geom_ribbon(aes(ymin=ci_lower_50, ymax=ci_upper_50), alpha = 0.2, colour = NA)+
    geom_line(aes(y=mean_25),linetype=2, linewidth=1)+
    geom_ribbon(aes(ymin=ci_lower_25, ymax=ci_upper_25), alpha = 0.2, colour = NA)+
    geom_line(aes(y=mean_75),linetype=2, linewidth=1)+
    geom_ribbon(aes(ymin=ci_lower_75, ymax=ci_upper_75), alpha = 0.2, colour = NA)+
    scale_color_manual(name = "Arms",labels = c("No Treatment", "Treatment 1", "Treatment 2","Treatment 3","Treatment 4","Treatment 5"), values = c("#E69965","#3F78C1", "#C84D4C","#94C47D","#874290", "#888")) +
    scale_fill_manual(name = "Arms",labels = c("No Treatment", "Treatment 1", "Treatment 2","Treatment 3","Treatment 4","Treatment 5"), values = c("#E69965","#3F78C1", "#C84D4C","#94C47D","#874290", "#888")) +
    xlab("Time (Day)")+
    xlim(0, timeLimit)+
    theme_bw()+
    scale_y_log10(labels = power_of_ten_labels)+
    theme(legend.position = "bottom",legend.title = element_text(size = 15),legend.text = element_text(size = 15))+
    theme(axis.title.x = element_text(face = 'bold', size = 17),
          axis.title.y = element_text(face = 'bold', size = 17),
          axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
          strip.text.x = element_text(face = 'bold', size = 15))
  
  # vp <- vp+geom_text(aes(y=timeLimit, x=unique(delayTime), label = "Drug"), colour = "red", hjust = 1, size = 5, nudge_x = 0) +
  #   annotate("segment", y=0, yend=timeLimit, x=delayTime, xend = delayTime, linetype="dashed", linewidth=1)
  
  # vp <- vp+ ylab(paste0("Viral Load"))
  vp <- vp+ ylab(paste0("Viral Load (", Unit,")"))
  return(vp)
}
power_of_ten_labels <- function(x) {
  parse(text = paste0("10^", round(log10(x),digits = 1)))
}
# define the plot function outside of the server
pkVisualise <- function(testDF, logCheck = TRUE, targetEC = 'EC50', freeDrug){
  pk <- c()
  # y_length <- c()
  if(!isTruthy(testDF$tissue_qt)){
    # y_ength <- power_of_ten_labels(testDF$concentration_qt$qt_50)
    pk <- ggplot(data=testDF$concentration_qt,aes(x=Time/24))+
      geom_line(aes(y=qt_50), color = "#f46e32",linetype=1, linewidth=1)+
      geom_ribbon(aes(ymin=qt_025, ymax=qt_975), fill = "#f46e32", alpha = 0.2)+
      xlab("Time (day)")+
      theme_bw()+
      theme(legend.position = "none")+
      theme(axis.title.x = element_text(face = 'bold', size = 17),
            axis.title.y = element_text(face = 'bold', size = 17),
            legend.text=element_text(size=15),
            axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 15))
  }else{
    y_ength <- power_of_ten_labels(testDF$tissue_qt$qt_50)
    pk <- ggplot(data=testDF$tissue_qt,aes(x=Time/24))+
      geom_line(aes(y=qt_50, color = Tissue),linetype=1, linewidth=1)+
      geom_ribbon(aes(ymin=qt_025, ymax=qt_975, fill = Tissue), alpha = 0.2)+
      labs(color = "Site", fill = "Site")+
      xlab("Time (day)")+
      theme_bw()+
      theme(legend.position="bottom", legend.title = element_text(size = 15),legend.text = element_text(size = 15))+
      theme(legend.text=element_text(size=11), legend.box.margin = margin(t = -10))+
      theme(axis.title.x = element_text(face = 'bold', size = 17),
            axis.title.y = element_text(face = 'bold', size = 17),
            legend.text=element_text(size=15),
            axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 15))
  }
  
  # 03/07: When we use the protein binding from Mamada et al. We will show the "Free Plasma"
  # If there is no number, we assume 1 and show the "Total Plasma". We will also generate a warning message to indicate users.
  if(logCheck){
    pk <- pk+scale_y_log10(labels = power_of_ten_labels)
    # if(!isTruthy(testDF$tissue_qt)){
    #   pk <- ggplot(data=testDF$concentration_qt,aes(x=Time/24))+
    #     geom_line(aes(y=log10(qt_50)), color = "#f46e32",linetype=1, linewidth=1)+
    #     geom_ribbon(aes(ymin=log10(qt_025), ymax=log10(qt_975)), fill = "#f46e32", alpha = 0.2)+
    #     xlab("Time (day)")+
    #     theme_bw()+
    #     theme(legend.position = "none")+
    #     theme(axis.title.x = element_text(face = 'bold', size = 17),
    #           axis.title.y = element_text(face = 'bold', size = 17),
    #           legend.text=element_text(size=15),
    #           axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
    #           axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
    #           strip.text.x = element_text(face = 'bold', size = 15))
    # }else{
    #   pk <- ggplot(data=testDF$tissue_qt,aes(x=Time/24))+
    #     geom_line(aes(y=log10(qt_50), color = Tissue),linetype=1, linewidth=1)+
    #     geom_ribbon(aes(ymin=log10(qt_025), ymax=log10(qt_975), fill = Tissue), alpha = 0.2)+
    #     labs(color = "Site", fill = "Site")+
    #     xlab("Time (day)")+
    #     theme_bw()+
    #     theme(legend.position="bottom", legend.title = element_text(size = 15),legend.text = element_text(size = 15))+
    #     theme(legend.text=element_text(size=11), legend.box.margin = margin(t = -10))+
    #     theme(axis.title.x = element_text(face = 'bold', size = 17),
    #           axis.title.y = element_text(face = 'bold', size = 17),
    #           legend.text=element_text(size=15),
    #           axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
    #           axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
    #           strip.text.x = element_text(face = 'bold', size = 15))
    # }
  }else{
    pk <- pk
  }
  # print(freeDrug)
  if(freeDrug){
    if(!isTruthy(testDF$tissue_qt)){
      pk <- pk+ylab("Free Plasma Concentration (mg/L)")
    }else{
      pk <- pk+ylab("Free Concentration (mg/L)")
    }
  }else{
    if(!isTruthy(testDF$tissue_qt)){
      pk <- pk+ylab("Total Plasma Concentration (mg/L)")
    }else{
      pk <- pk+ylab("Total Concentration (mg/L)")
    }
  }
  
  if(targetEC == 'EC90'){
    # if(logCheck){
    #   pk <- pk+geom_text(aes(x=max(testDF$concentration_qt$Time/24), y=log10(unique(testDF$ec90)), label = "EC90"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
    #     annotate("segment", x=0, xend=max(testDF$concentration_qt$Time/24), y=log10(testDF$ec90), yend=log10(testDF$ec90), linetype="dashed", linewidth=1)
    # }else{
      pk <- pk+geom_text(aes(x=max(testDF$concentration_qt$Time/24), y=unique(testDF$ec90), label = "EC90"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
        annotate("segment", x=0, xend=max(testDF$concentration_qt$Time/24), y=testDF$ec90, yend=testDF$ec90, linetype="dashed", linewidth=1)
    # }
  }else{
    # if(logCheck){
    #   pk <- pk+geom_text(aes(x=max(testDF$concentration_qt$Time/24), y=log10(unique(testDF$ec50)), label = "EC50"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
    #     annotate("segment", x=0, xend=max(testDF$concentration_qt$Time/24), y=log10(testDF$ec50), yend=log10(testDF$ec50), linetype="dashed", linewidth=1)
    # }else{
      pk <- pk+geom_text(aes(x=max(testDF$concentration_qt$Time/24), y=unique(testDF$ec50), label = "EC50"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
        annotate("segment", x=0, xend=max(testDF$concentration_qt$Time/24), y=testDF$ec50, yend=testDF$ec50, linetype="dashed", linewidth=1)
    # }
  }
  return(pk)
}

dosingRegimenTable <- function(input, tabNo){
  
  tempRegimen <- c()
  tempRegimen[['Treatment']] <- tabNo
  tempRegimen[['Drug']] <- isolate(input[[paste0("drugNameInput", as.numeric(readr::parse_number(input[[paste0("drugControl_", tabNo)]])))]])
  if(!isolate(input[[paste0("doseControl_", tabNo)]])){
    tempRegimen[['Loading Dose (mg)']] <- isolate(input[[paste0("init1_1_", tabNo)]])
    tempRegimen[['Maintenance Dose (mg)']] <- isolate(input[[paste0("amt1_1_", tabNo)]])
  }else{
    tempRegimen[['Loading Dose (mg)']] <- isolate(input[[paste0("init1_1_", tabNo)]]*isolate(input$bw))
    tempRegimen[['Maintenance Dose (mg)']] <- isolate(input[[paste0("amt1_1_", tabNo)]]*isolate(input$bw))
  }
  
  tempRegimen[['Dosing Interval (h)']] <- isolate(input[[paste0("ii1_", tabNo)]])
  tempRegimen[['Number of Doses']] <- as.integer(floor(isolate(input[[paste0("D1_", tabNo)]]*24)%/%isolate(input[[paste0("ii1_", tabNo)]])))
  return(as_tibble(tempRegimen))
}

# 07/21: fix to the first drug tab; Need to be changed later
ptaVisualise <- function(testDF, controlFlow){
  
  tempDF <- testDF$pta90Steady
  if(controlFlow$ecSelect == "EC50"){
    tempDF <- testDF$pta50Steady
  }
  p1 <- ggplot(data=tempDF,aes(x=Concentration))
  if(length(unique(tempDF$Tissue))<=1){
    p1 <- p1+geom_line(aes(y=PTA, group = Threshold, color = Threshold), linetype=1, linewidth=1)+
      geom_point(aes(y=PTA,group = Threshold, color = Threshold), size=2)+
      xlab("")+
      ylab("PTA (%)")+
      ylim(0,100)+
      theme_bw()+
      theme(
        legend.position = "None"
      )+
      theme(legend.text=element_text(size=15), legend.box.margin = margin(t = -50))+
      guides(color = guide_legend(title = "Efficacy threshold"))+
      xlim(0, max(tempDF$Concentration))+
      theme(axis.title.x=element_blank(),
            axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.title.y = element_text(face = 'bold', size = 17),
            axis.text.y = element_text(face = 'bold', size = 15, color = 'black')
      )
  }else{
    p1 <- p1+geom_line(aes(y=PTA, group = Tissue, color = Tissue), linetype=1, linewidth=1)+
      geom_point(aes(y=PTA,group = Tissue, color = Tissue), size=2)+
      xlab("")+
      ylab("PTA (%)")+
      ylim(0,100)+
      theme_bw()+
      # theme(
      #   legend.position = "None"
      # )+
      theme(legend.text=element_text(size=15), legend.box.margin = margin(t = -50))+
      theme(legend.position="bottom", legend.title = element_text(size = 15),legend.text = element_text(size = 15))+
      guides(color = guide_legend(title = "Efficacy threshold"))+
      xlim(0, max(tempDF$Concentration))+
      theme(axis.title.x=element_blank(),
            axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.title.y = element_text(face = 'bold', size = 17),
            axis.text.y = element_text(face = 'bold', size = 15, color = 'black')
      )
  }
  
  widthTemp <- max(tempDF$Concentration)/17
  p2 <- ggplot()
  if(length(controlFlow$ecHist)>=1){
    tempHist <- controlFlow$ecHist[[testDF$drugNo]]
    if(controlFlow$ecSelect == "EC50"){
      tempHist <- controlFlow$ec50Hist[[testDF$drugNo]]
    }
    # tempDF$Concentration limits the performance
    tempHist <- tempHist[tempHist$value <= max(tempDF$Concentration), ]
    p2 <- ggplot()+
      geom_histogram(data = tempHist,binwidth= widthTemp,position = "identity",
                     aes(value,y = after_stat(count)),alpha = 0.2)+
      theme_bw()+
      xlim(0, max(tempDF$Concentration))+
      theme(legend.position = "none")+
      theme(axis.title.x = element_text(face = 'bold', size = 17),
            axis.title.y = element_text(face = 'bold', size = 17),
            axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 15)
      )+
      xlab(paste0(controlFlow$ecSelect, " (mg/L)"))+
      ylab("Count")
    max_bin <- max(ggplot_build(p2)$data[[1]]$count)
    p2 <- p2 + ylim(0, max_bin+5)
  }
  
  return(plot_grid(p1,p2, align = "hv", ncol = 1, rel_heights = c(3/4, 1/4)))
}

ptaTable <- function(testDF, controlFlow){
  tempTable <- (testDF$ptaMinMax)
  
  rltTab <- c()
  if("Tissue" %in% colnames(tempTable)){
    rltTab$Site <- unique(tempTable$Tissue)
  }else{
    rltTab$Site <- "Plasma"
  }
  
  rltTab[[paste0("Min",controlFlow$ecSelect, " (mg/L)")]] <- tempTable$Concentration[seq(1,nrow(tempTable),2)]
  rltTab[[paste0("MaxPTA (%)")]] <- tempTable$PTA[seq(1,nrow(tempTable),2)]
  rltTab[[paste0("Max",controlFlow$ecSelect, " (mg/L)")]] <- tempTable$Concentration[seq(2,nrow(tempTable),2)]
  rltTab[[paste0("MinPTA (%)")]] <- tempTable$PTA[seq(2,nrow(tempTable),2)]
  rltTab$Target <- unique(tempTable$Threshold)
  
  rltTab <- as_tibble(rltTab)
  return(rltTab)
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

calVLThreshold <- function(quantile_virus, threshold, column = "qt_50"){
  vlLast <- quantile_virus[quantile_virus[[column]] >threshold,]
  # print(vlLast)
  if(nrow(vlLast)!=0){
    return(vlLast$Time[nrow(vlLast)])
  }else{
    return(0)
  }
  
}
calMinQuantile <- function(quantile_concentration, steadyTime, digits = 2){
  cmin <- min(quantile_concentration$qt_50[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  cmin025 <- min(quantile_concentration$qt_025[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  cmin975 <- min(quantile_concentration$qt_975[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  
  return(paste0(format(cmin, nsmall = digits), " (",format(cmin025, nsmall = digits),", ",format(cmin975, nsmall = digits),")"))
}
calMaxQuantile <- function(quantile_concentration, steadyTime, digits = 2){
  cmax <- max(quantile_concentration$qt_50[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  cmax025 <- max(quantile_concentration$qt_025[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  cmax975 <- max(quantile_concentration$qt_975[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  
  return(paste0(format(cmax, nsmall = digits), " (",format(cmax025, nsmall = digits),", ",format(cmax975, nsmall = digits),")"))
}

calAUCQuantile <- function(quantile_concentration, steadyTime, interval = 24, partition = 1, digits = 2){

  if(steadyTime+interval > max(quantile_concentration$Time)){
    steadyTime <- max(quantile_concentration$Time) - interval
  }
  AUC <- (quantile_concentration$qt_50[quantile_concentration$Time == (steadyTime+interval)]*partition - quantile_concentration$qt_50[quantile_concentration$Time == steadyTime]*partition) %>% round(., digits = digits)
  AUC025 <- (quantile_concentration$qt_025[quantile_concentration$Time == (steadyTime+interval)]*partition - quantile_concentration$qt_025[quantile_concentration$Time == steadyTime]*partition) %>% round(., digits = digits)
  AUC975 <- (quantile_concentration$qt_975[quantile_concentration$Time == (steadyTime+interval)]*partition - quantile_concentration$qt_975[quantile_concentration$Time == steadyTime]*partition) %>% round(., digits = digits)
  
  return(paste0(format(AUC, nsmall = digits), " (",format(AUC025, nsmall = digits),", ",format(AUC975, nsmall = digits),")"))
}


# define the typical one-compartmental model

oneCompartment <- "    
    Vc <- tv.Vc*exp(eta.Vc)
    C_centr <- centr/Vc * fu # free drug concentration
    CL <-  tv.CL*exp(eta.CL) ## This is coded as a variable in the model
    ke <- CL/Vc
    
    d/dt(depot) <- -Ka*depot
    d/dt(centr) <- Ka*depot*FBio - ke*centr"

tclModel <- "
      E   = (emax*C_centr^gamma)/(ec50^gamma+C_centr^gamma);

      beta = beta*exp(eta.b);
      delta = delta*exp(eta.d);
      rho = rho*exp(eta.r);

      d/dt(T)       = -beta*V*T;
      d/dt(I)       = beta*V*T - delta*I;
      d/dt(V)       = (1-E)*rho*I - c*V;

      d/dt(auc) = V;
      auc(0) = 0
    "

clinicalTCL <- "

    beta = beta*exp(eta.b);
    delta = delta*exp(eta.d);
    rho = rho*exp(eta.r);

    E = (emax*C_centr^gamma)/(ec50^gamma+C_centr^gamma);

    if (time < 15.9){
      flag <- 0
    } else {
      flag <- 1
    }

    d/dt(T)  = -beta*T*V - psi*Ip*T + rho*R;
    d/dt(R)  = psi*Ip*T - rho*R;
    d/dt(Ie) = beta*T*V - kappa*Ie;
    d/dt(Ip) = kappa*Ie - delta*Ip - flag*m*Ip;
    d/dt(V)  = (1-E)*pi*Ip - c*V;
    d/dt(auc)   <- V
    auc(0) = 0

    "

