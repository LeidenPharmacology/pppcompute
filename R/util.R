# set up the QSPR
library(reticulate)

# It needs to be in a global environment setup
pyDetect <- FALSE
py_require(c("qsprpred==3.0.2", "ml2json==0.3.2"), python_version = "3.10.14")
pyDetect <- length("pkpredict" %in% conda_list())>0 # This is for the checking of environment
use_condaenv("pkpredict")
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
calcpk <- import("calculate_pk")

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
    geom_ribbon(aes(ymin=qt_025, ymax=qt_975), alpha = 0.2)+
    scale_color_manual(name = "",labels = c("No Treatment", "Treatment"), values = c("#E69965","#11772D")) +
    scale_fill_manual(name = "",labels = c("No Treatment", "Treatment"), values = c("#E69965","#11772D")) +
    xlab("Time (day)")+
    xlim(0, timeLimit)+
    theme_bw()+
    scale_y_log10()+
    theme(legend.position = "bottom",legend.title = element_text(size = 12),legend.text = element_text(size = 12))+
    theme(axis.title.x = element_text(face = 'bold', size = 15),
          axis.title.y = element_text(face = 'bold', size = 15),
          axis.text.x = element_text(face = 'bold', size = 12, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 12, color = 'black'),
          strip.text.x = element_text(face = 'bold', size = 12))
  
  vp <- vp+geom_text(aes(x=timeLimit, y=unique(Threshold), label = "Reference"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
    annotate("segment", x=0, xend=timeLimit, y=Threshold, yend=Threshold, linetype="dashed", linewidth=1)
  vp <- vp+geom_text(aes(y=timeLimit, x=unique(delayTime), label = "Drug"), colour = "orange", hjust = 1, size = 5, nudge_x = 0) +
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
    scale_y_log10()+
    theme(legend.position = "bottom",legend.title = element_text(size = 12),legend.text = element_text(size = 12))+
    theme(axis.title.x = element_text(face = 'bold', size = 15),
          axis.title.y = element_text(face = 'bold', size = 15),
          axis.text.x = element_text(face = 'bold', size = 12, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 12, color = 'black'),
          strip.text.x = element_text(face = 'bold', size = 12))
  
  # vp <- vp+geom_text(aes(y=timeLimit, x=unique(delayTime), label = "Drug"), colour = "red", hjust = 1, size = 5, nudge_x = 0) +
  #   annotate("segment", y=0, yend=timeLimit, x=delayTime, xend = delayTime, linetype="dashed", linewidth=1)
  
  # vp <- vp+ ylab(paste0("Viral Load"))
  vp <- vp+ ylab(paste0("Viral Load (", Unit,")"))
  return(vp)
}

# define the plot function outside of the server
pkVisualise <- function(testDF, logCheck = TRUE, targetEC = 'EC50', freeDrug){
  pk <- c()
  if(!isTruthy(testDF$tissue_qt)){
    pk <- ggplot(data=testDF$concentration_qt,aes(x=Time/24))+
      geom_line(aes(y=qt_50), color = "#f46e32",linetype=1, linewidth=1)+
      geom_ribbon(aes(ymin=qt_025, ymax=qt_975), fill = "#f46e32", alpha = 0.2)+
      xlab("Time (day)")+
      theme_bw()+
      theme(legend.position = "none")+
      theme(axis.title.x = element_text(face = 'bold', size = 15),
            axis.title.y = element_text(face = 'bold', size = 15),
            axis.text.x = element_text(face = 'bold', size = 12, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 12, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 12))
  }else{
    pk <- ggplot(data=testDF$tissue_qt,aes(x=Time/24))+
      geom_line(aes(y=qt_50, color = Tissue),linetype=1, linewidth=1)+
      geom_ribbon(aes(ymin=qt_025, ymax=qt_975, fill = Tissue), alpha = 0.2)+
      xlab("Time (day)")+
      theme_bw()+
      theme(legend.position="bottom", legend.title = element_text(size = 12),legend.text = element_text(size = 12))+
      theme(legend.text=element_text(size=11), legend.box.margin = margin(t = -10))+
      theme(axis.title.x = element_text(face = 'bold', size = 15),
            axis.title.y = element_text(face = 'bold', size = 15),
            axis.text.x = element_text(face = 'bold', size = 12, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 12, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 12))
  }
  
  # 03/07: When we use the protein binding from Mamada et al. We will show the "Free Plasma"
  # If there is no number, we assume 1 and show the "Total Plasma". We will also generate a warning message to indicate users.
  if(logCheck){
    pk <- pk+scale_y_log10()
  }else{
    pk <- pk
  }
  print(freeDrug)
  if(freeDrug){
    pk <- pk+ylab("Free Plasma Concentration (mg/L)")
  }else{
    pk <- pk+ylab("Total Plasma Concentration (mg/L)")
  }
  
  if(targetEC == 'EC90'){
    pk <- pk+geom_text(aes(x=max(testDF$concentration_qt$Time/24), y=unique(testDF$ec90), label = "EC90"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
      annotate("segment", x=0, xend=max(testDF$concentration_qt$Time/24), y=testDF$ec90, yend=testDF$ec90, linetype="dashed", linewidth=1)
  }else{
    pk <- pk+geom_text(aes(x=max(testDF$concentration_qt$Time/24), y=unique(testDF$ec50), label = "EC50"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
      annotate("segment", x=0, xend=max(testDF$concentration_qt$Time/24), y=testDF$ec50, yend=testDF$ec50, linetype="dotted", linewidth=1)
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
      theme(legend.text=element_text(size=12), legend.box.margin = margin(t = -50))+
      guides(color = guide_legend(title = "Efficacy threshold"))+
      xlim(0, max(tempDF$Concentration))+
      theme(axis.title.x=element_blank(),
            axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.title.y = element_text(face = 'bold', size = 15),
            axis.text.y = element_text(face = 'bold', size = 12, color = 'black')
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
      theme(legend.text=element_text(size=12), legend.box.margin = margin(t = -50))+
      theme(legend.position="bottom", legend.title = element_text(size = 12),legend.text = element_text(size = 12))+
      guides(color = guide_legend(title = "Efficacy threshold"))+
      xlim(0, max(tempDF$Concentration))+
      theme(axis.title.x=element_blank(),
            axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.title.y = element_text(face = 'bold', size = 15),
            axis.text.y = element_text(face = 'bold', size = 12, color = 'black')
      )
  }
  
  widthTemp <- max(tempDF$Concentration)/20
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
    theme(axis.title.x = element_text(face = 'bold', size = 15),
          axis.title.y = element_text(face = 'bold', size = 15),
          axis.text.x = element_text(face = 'bold', size = 12, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 12, color = 'black'),
          strip.text.x = element_text(face = 'bold', size = 12)
    )+
    xlab(paste0(controlFlow$ecSelect, " (mg/L)"))
  max_bin <- max(ggplot_build(p2)$data[[1]]$count)
  p2 <- p2 + ylim(0, max_bin+5)
  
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