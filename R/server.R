fmt<-function(x){format(x,nsmall = 2,scientific = FALSE)}

rltSummaryText <- function(input, tabNo){
  tempText <- HTML(paste("The dosing regimen includes:",
                         "<ul>",
                         "<li>Loading dose: ", input[[paste0("init1_1_", tabNo)]]*input$bw," mg; 
                         Maintenance dose: ",input[[paste0("amt1_1_", tabNo)]]*input$bw," mg;
                         Dosing interval: ", input[[paste0("ii1_", tabNo)]]," hours;
                         Treatment duration: ", input[[paste0("D1_", tabNo)]]," days;</li>",
                         "</ul>"))
  return(tempText)
}
# viral dynamics plot
viralDynamicsVisualise <- function(virusExtra, Threshold = 1e4, Unit = "Copies/mL", timeLimit){
  vp <- c()
  vp <- ggplot(data=virusExtra$virus_qt,aes(x=Time))+
    geom_line(aes(y=qt_50), color = "#11772D",linetype=1, linewidth=1)+
    geom_ribbon(aes(ymin=qt_025, ymax=qt_975), fill = "#11772D", alpha = 0.2)+
    xlab("Time (Day)")+
    xlim(0, timeLimit)+
    theme_bw()+
    scale_y_log10()+
    theme(legend.position = "none")+
    theme(axis.title.x = element_text(face = 'bold', size = 15),
          axis.title.y = element_text(face = 'bold', size = 15),
          axis.text.x = element_text(face = 'bold', size = 12, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 12, color = 'black'),
          strip.text.x = element_text(face = 'bold', size = 12))
  
  vp <- vp+geom_text(aes(x=timeLimit, y=unique(Threshold), label = "Reference"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
    annotate("segment", x=0, xend=timeLimit, y=Threshold, yend=Threshold, linetype="dashed", linewidth=1)
  
  vp <- vp+ ylab(paste0("Viral Load (", Unit,")"))
  # vp <- vp+ ylab(paste0("Viral Load"))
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
    scale_color_manual(name = "Arms",labels = c("Control", "Treatment 1", "Treatment 2","Treatment 3","Treatment 4","Treatment 5"), values = c("#E69965","#3F78C1", "#C84D4C","#94C47D","#874290", "#888")) +
    scale_fill_manual(name = "Arms",labels = c("Control", "Treatment 1", "Treatment 2","Treatment 3","Treatment 4","Treatment 5"), values = c("#E69965","#3F78C1", "#C84D4C","#94C47D","#874290", "#888")) +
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
  
  # vp <- vp+geom_text(aes(x=timeLimit, y=unique(Threshold), label = "Reference"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
  #   annotate("segment", x=0, xend=timeLimit, y=Threshold, yend=Threshold, linetype="dashed", linewidth=1)
  
  # vp <- vp+ ylab(paste0("Viral Load"))
  vp <- vp+ ylab(paste0("Viral Load (", Unit,")"))
  return(vp)
}

# define the plot function outside of the server
pkVisualise <- function(testDF, logCheck = TRUE, targetEC = 'EC90'){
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
    pk <- pk+scale_y_log10()+ylab("Free Plasma Concentration (mg/L)")
  }else{
    pk <- pk+ylab("Free Plasma Concentration (mg/L)")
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
  tempRegimen[['Drug']] <- input[[paste0("drugNameInput", as.numeric(readr::parse_number(input[[paste0("drugControl_", tabNo)]])))]]
  if(!input[[paste0("doseControl_", tabNo)]]){
    tempRegimen[['Loading Dose (mg)']] <- input[[paste0("init1_1_", tabNo)]]
    tempRegimen[['Maintenance Dose (mg)']] <- input[[paste0("amt1_1_", tabNo)]]
  }else{
    tempRegimen[['Loading Dose (mg)']] <- input[[paste0("init1_1_", tabNo)]]*input$bw
    tempRegimen[['Maintenance Dose (mg)']] <- input[[paste0("amt1_1_", tabNo)]]*input$bw
  }

  tempRegimen[['Dosing Interval (h)']] <- input[[paste0("ii1_", tabNo)]]
  tempRegimen[['Number of Doses']] <- as.integer(floor((input[[paste0("D1_", tabNo)]]*24)%/%input[[paste0("ii1_", tabNo)]]))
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

# Define server logic required to draw a histogram
server <- function(input, output, session) {
  controlFlow <- reactiveValues(
    ecHist = list(),
    ec50Hist = list(),
    ecRecord = list(),
    currentDR = list(),
    loadModel = list(),
    drugRecord = list(),
    treatmentRecord = list(),
    drugTable = list()
  )
  controlFlow$queryTable <- reactiveValues()
  controlFlow$pkTable <- reactiveValues()# this is new for getting pk value
  # controlFlow$drugTable <- reactiveValues()
  controlFlow$pkOtherTable <- reactiveValues()# this is new for getting pk value
  controlFlow$pkTissueTable <- reactiveValues()#this is new for getting tissue partition
  controlFlow$popModel <- reactiveValues()#this is new for getting model library records
  controlFlow$icTable <- reactiveValues()# this is new for getting ic50/ec50 values
  controlFlow$displayTable <- reactiveValues()
  controlFlow$vdss <- reactiveValues()
  controlFlow$cl <- reactiveValues()
  controlFlow$fbio <- reactiveValues()
  controlFlow$proteinBinding <- reactiveValues()
  # controlFlow$ecRecord <- reactiveValues()
  # controlFlow$ecHist <- reactiveValues() # this is parameter containing EC90 values
  # controlFlow$ec50Hist <- reactiveValues()
  controlFlow$virusList <- reactiveValues()
  controlFlow$omega <- replicate(5, c(0.2^2, 0.2^2), simplify = FALSE) #c("est.vd", "est.cl")
  controlFlow$simulate <- reactiveValues()
  controlFlow$ecSelect <- reactiveValues()
  controlFlow$dosingRegimen <- reactiveValues()
  controlFlow$vdList <- reactiveValues()
  controlFlow$currentDrugTab <- reactiveValues() # This is a current solution to prevent the delay of input$multipleDrugSelection
  controlFlow$refDR <- reactiveValues()
  controlFlow$covariateRef <- reactiveValues()
  controlFlow$covariateList <- reactiveValues()
  resultRecord <- reactiveValues()
  resultRecord$result <- reactiveValues()
  message.id <- NULL
  rv <- reactiveValues(keep_track = c(1)) # create one for checking the tab panel number
  rv$current_tab <- 1
  
  rvDrug <- reactiveValues(keep_track = c(1)) # create one for checking the tab panel number
  rvDrug$current_tab <- 1
  
  #locally load the connection of the database
  # pppDB <- dbConnect(RSQLite::SQLite(), paste0(dirname(getwd()),"/R/Data/PPP_db.sqlite"))
  pppDB <- dbConnect(RSQLite::SQLite(), paste0("Data/PPP_db.sqlite"))
  
  #All database initilisation; used to be in observe()
  initialDB <- observe({
    controlFlow$virusList <- dbReadTable(pppDB, "Virus_Info")
    
    #virus name
    virusName <- paste(controlFlow$virusList$Virus.Name,"(",controlFlow$virusList$Virus,")")
    virusFamily <- controlFlow$virusList$Virus.Family %>% unique
    virusGroup <- controlFlow$virusList$Virus.Group %>% unique
    updateSelectizeInput(session, inputId = "virusInput", choices = c("Select Virus"="", sort(virusName)))
    updateSelectizeInput(session, inputId = "virusFamilyInput", choices = c("Select Viral Family"="", sort(virusFamily)))
    updateSelectizeInput(session, inputId = "virusGroupInput", choices = c("Select Viral Group"="", sort(virusGroup)))
    
    #initialise the dosing regimen
    tempDF <- data.frame(initial_dose = 5, maintain_dose = 5, dosing_interval = 24, duration = 6)
    controlFlow$currentDR[[1]] <- tempDF
    controlFlow$refDR <- tempDF
    controlFlow$currentDrugTab <- c(0)
    controlFlow$ecSelect <- "EC50"
    #initialise the dosing panel 1
    output[[paste0("ld_", 1)]] <- renderUI({
      numericInput((paste0("init1_1_", 1)), HTML("Loading Dose (mg/kg): <br/><br/>"), value = controlFlow$currentDR[[1]]$initial_dose, min = 0, max = 30, step = 1)
    })
    #read covariate list, later integrated with the other pppDB
    controlFlow$covariateRef <- read_excel(path = "Data/covariate_PPP.xlsx", sheet = 1)
    controlFlow$covariateList <- c("WGT")
    
    #once it is finished, destroy this observer
    initialDB$destroy()
  })
  
<<<<<<< HEAD
  observeEvent(input$drugNameInput, {

    if(input$drugNameInput != input$virusInput){
      drugTable <- controlFlow$displayTable[controlFlow$displayTable$Name==input$drugNameInput,]
      controlFlow$drugTable <- drugTable
      pkParameter <- controlFlow$pkTable[controlFlow$pkTable$Name==input$drugNameInput,]
      pkOtherParameter <- controlFlow$pkOtherTable[controlFlow$pkOtherTable$Name==input$drugNameInput,]
      ecParameter <- controlFlow$icTable[controlFlow$icTable$Name==input$drugNameInput,]
      
      controlFlow$vdss <- NA
      if(nrow(pkParameter)!=0){
        controlFlow$vdss <- pkParameter$volume_of_distribution[1]
        controlFlow$omega[1] <- var(log(pkParameter$volume_of_distribution))
      }
      controlFlow$cl <- NA
      if(nrow(pkParameter)!=0){
        controlFlow$cl <- pkParameter$clearance[1]
        controlFlow$omega[2] <- var(log(pkParameter$clearance))
      }
      if(all(is.na(controlFlow$omega))){
        controlFlow$omega <- c(0.2^2, 0.2^2)
      }
      controlFlow$fbio <- NA
      controlFlow$proteinBinding <- NA
      if(nrow(pkOtherParameter)!=0){
        controlFlow$fbio <- pkOtherParameter$Bioavailability[1]
        controlFlow$proteinBinding <- pkOtherParameter$Protein_binding[1]
      }
      
      updateNumericInput(session = session, inputId = "vdss", value = controlFlow$vdss)
      updateNumericInput(session = session, inputId = "cl", value = controlFlow$cl)
      updateNumericInput(session = session, inputId = "FBio", value = controlFlow$fbio)
      updateNumericInput(session = session, inputId = "proteinBinding", value = controlFlow$proteinBinding)
      #update the pk/pd parameters
      choiceList <- c(50000)
      ecParameter <- ecParameter[((ecParameter$standard_type=='EC50'|ecParameter$standard_type=='IC50') & ecParameter$Name==input$drugNameInput & ecParameter$standard_units == 'nM'),]
      ecParameter <- na.omit(ecParameter)

      if(nrow(ecParameter)!=0){
        choiceList <- median(ecParameter$standard_value)
        ecParameter$value <- as.numeric(ecParameter$standard_value)*drugTable$full_MW[1]/1e3/1e3 # now is output EC50
        #sanity check
        for(i in 1:nrow(ecParameter)){
          if(grepl("ug", ecParameter[i,]$standard_units)){
            ecParameter[i,]$value <- ecParameter[i,]$standard_value
          }
        }
        
        controlFlow$ec50Hist <- ecParameter
        
        ecParameter$value <- ecParameter$value*(90/(100-90))^(sqrt(1)) # now is output EC90
        controlFlow$ecHist <- ecParameter
        
        tempRange <- c()
        if(is.na(input$virusInput) || input$virusInput==""){
          tempRange[[1]] <- ecParameter
        }else{
          tempRange <- ecParameter %>% group_by(Virus) %>% group_split
        }
        
        tempStart <- c()
        tempEnd <- c()
        tempVirus <- c()
        for(z in 1:length(tempRange)){
          #change ec50 to ec90
          tempStart <- append(tempStart, min(tempRange[[z]]$value))
          tempEnd <- append(tempEnd, max(tempRange[[z]]$value))
          tempVirus <- append(tempVirus, unique(tempRange[[z]]$Virus))
        }
        
        dataRanges <- data.frame(
          from=tempStart,
          to=tempEnd,
          Virus = tempVirus
        )
        controlFlow$ecRecord <- dataRanges
      }
      updateNumericInput(inputId = 'ec50', session = session,value = choiceList)
      
      #Add the drug dosing regimen from the dataset 04-10-2025
      #The initial dosing regimen will be updated before selecting a drug
      controlFlow$currentDR <- controlFlow$refDR
      
      if(nrow(controlFlow$dosingRegimen)>0){
        tempDR <- controlFlow$dosingRegimen[controlFlow$dosingRegimen$Name == input$drugNameInput,]
        print(tempDR)
        if(isTruthy(tempDR)){
          if(nrow(tempDR)<=0){
            #update all back to initial currentDR
            for (tabNo in 1:(rv$keep_track)){
              #update the dosing regimen
              updateNumericInput(inputId = paste0("init1_1_", tabNo), session = session,value = controlFlow$currentDR$initial_dose)
              updateNumericInput(inputId = paste0("D1_", tabNo), session = session,value = controlFlow$currentDR$duration)
              updateNumericInput(inputId = paste0("amt1_1_", tabNo), session = session,value = controlFlow$currentDR$maintain_dose)
              updateNumericInput(inputId = paste0("ii1_", tabNo), session = session,value = controlFlow$currentDR$dosing_interval)
            }
            
            return()
          }
          #update the dosing regimen from the dataset
          controlFlow$currentDR <- data.frame(initial_dose = floor(max(tempDR$load.dose%>% as.numeric)/70.0), 
                                              maintain_dose = floor(max(tempDR$main.dose%>% as.numeric)/70.0), 
                                              dosing_interval = max(tempDR$dose.int), 
                                              duration = max(tempDR$duration))
        }
        #update the new dosing regimen
        for (tabNo in 1:(rv$keep_track)){
          #update the dosing regimen
          updateNumericInput(inputId = paste0("init1_1_", tabNo), session = session,value = controlFlow$currentDR$initial_dose)
          updateNumericInput(inputId = paste0("D1_", tabNo), session = session,value = controlFlow$currentDR$duration)
          updateNumericInput(inputId = paste0("amt1_1_", tabNo), session = session,value = controlFlow$currentDR$maintain_dose)
          updateNumericInput(inputId = paste0("ii1_", tabNo), session = session,value = controlFlow$currentDR$dosing_interval)
        }
      }
      print(controlFlow$currentDR)
      
    }
    
  },ignoreInit = TRUE)
  
=======
  # The observer of viral family input; User control logic starting from here
  ## Section Viral Family and Virus Selection
>>>>>>> 49c3c88c088bc17869ee66699cb4de08a1580890
  observeEvent(input$virusFamilyInput, {
    virusFamily <- (input$virusFamilyInput)
    if(virusFamily==""){
      virusName <- sort(paste(controlFlow$virusList$Virus.Name,"(",controlFlow$virusList$Virus,")"))
      virusUpdateList <- virusName
    }else{
      virusUpdateList <- controlFlow$virusList[(controlFlow$virusList$Virus.Family==virusFamily),]
      virusName <- sort(paste(virusUpdateList$Virus.Name,"(",virusUpdateList$Virus,")"))
      virusUpdateList <- virusName
    }
    updateSelectizeInput(session, inputId = "virusInput", choices = c("Select Virus"="","New Virus" = NA,virusUpdateList))
    if(input$virusFamilyInput == "Coronaviridae"){
      controlFlow$vdList <- c("Generic Target-Cell-Limited Model" = "Default","Mod_Esmaeili_2024")
    }else{
      controlFlow$vdList <- c("Generic Target-Cell-Limited Model" = "Default")
    }
    
  })
  observeEvent(any(c(input$virusInput!="", input$virusFamilyInput!="")), {
    # Querying the virus information
    virus <- sub("\\ \\(.*", "", input$virusInput)
    virusTarget <- ""
    if(virus=="" || !is.na(virus)){
      virusTarget <- controlFlow$virusList[(controlFlow$virusList$Virus.Family==input$virusFamilyInput),]$Virus.Name
      virus <- controlFlow$virusList[(controlFlow$virusList$Virus.Family==input$virusFamilyInput),]$Virus
    }else{
      virusTarget <- controlFlow$virusList[(controlFlow$virusList$Virus.Name==virus),]
      virusTarget <- virusTarget[1,]$Virus
    }

    # Querying the drug list
    if(is.null(nrow(controlFlow$queryTable))){
      controlFlow$queryTable <- dbReadTable(pppDB, "Approved_Drug")
      controlFlow$queryTable <- controlFlow$queryTable[,-c(6,7)]
    }
    controlFlow$displayTable <- controlFlow$queryTable[(grepl(paste(c(virus, virusTarget),collapse="|"), controlFlow$queryTable$virus_names)),]
    controlFlow$displayTable <- controlFlow$displayTable[,-c(3:5)]
    # Update the first drug tab; Starting from the second tab, add the dynamic id
    # All initial drug will be consist with the first tab
    lapply(paste0('drugNameInput', c(1:rvDrug$keep_track)), function(id){
      updateSelectizeInput(inputId = id, session = session,choices = c(sort(unique(controlFlow$displayTable$Name))),server = TRUE, selected = "")
    })

    # Querying the following information and preparing for the drug Listener
    #after getting the drug list
    controlFlow$pkTable <- dbReadTable(pppDB, "Drug_PK_Property")
    controlFlow$pkTable <- controlFlow$pkTable[controlFlow$pkTable$chembl_id %in% controlFlow$displayTable$chembl_id,]
    controlFlow$pkOtherTable <- dbReadTable(pppDB, "Drug_PK_Other")
    controlFlow$pkTissueTable <- dbReadTable(pppDB, "Drug_Tissue_Partition")
    controlFlow$icTable <- dbReadTable(pppDB, "Bioassay_Virus_Drug")
    controlFlow$popModel <- dbReadTable(pppDB, "Drug_Model_Library")
    controlFlow$dosingRegimen <- dbReadTable(pppDB, "Dosing_Regimen_Drug")
    #filter drugs
    controlFlow$icTable <- controlFlow$icTable[controlFlow$icTable$chembl_id %in% controlFlow$displayTable$chembl_id,]
    #filter virus or virus family
    controlFlow$icTable <- controlFlow$icTable[(grepl(paste(c(virus, virusTarget),collapse="|"), controlFlow$icTable$Virus)),]
    controlFlow$icTable <- controlFlow$icTable[,-c(3:7,11:25)]
    controlFlow$icTable <- unique(controlFlow$icTable)

    controlFlow$dosingRegimen <- controlFlow$dosingRegimen[(grepl(paste(unique(controlFlow$displayTable$chembl_id),collapse="|"), controlFlow$dosingRegimen$chembl_id)),]
<<<<<<< HEAD
    if(nrow(controlFlow$dosingRegimen) <= 0){
      controlFlow$currentDR <- controlFlow$refDR
    }else{
      controlFlow$currentDR <- data.frame(initial_dose = controlFlow$dosingRegimen$load.dose[1], maintain_dose = controlFlow$dosingRegimen$main.dose[1], dosing_interval = controlFlow$dosingRegimen$dose.int[1], duration = controlFlow$dosingRegimen$duration[1])
    }
  })
  
  observeEvent(input$addDosingRegimen, {
=======
>>>>>>> 49c3c88c088bc17869ee66699cb4de08a1580890
    
    # Update the model library if model switch is true
    for(tabNo in 1:rvDrug$keep_track){
      if(input[[paste0("modelSwitch", tabNo)]]){
        
        presentList <- controlFlow$popModel[controlFlow$popModel$drug ==input[[paste0("drugNameInput",tabNo)]], ]
        updateSelectizeInput(session = session, inputId = paste0('modelSelection', tabNo), choices = c("Select Model"="", presentList$file_name),server = TRUE)
      }
    }

  })

  # ## Section Drug Selection and PK Parameters
  # For the rest of the drug tabs
  observeEvent(eventExpr = {
    buttons <- paste0("drugNameInput",1:rvDrug$keep_track)
    list_of_buttons = NULL
    for(var in buttons) {
      list_of_buttons <- append(list_of_buttons, input[[var]])
    }
    list_of_buttons
  }, {
<<<<<<< HEAD
    selectTab <- as.numeric(readr::parse_number(input$dosePanel))
    if(!input[[paste0("doseControl_", selectTab)]]){
      # updateNumericInput(session, paste0("init1_1_",selectTab), label = "Loading Dose (mg):", value = 5*input$bw)
      output[[paste0("ld_", selectTab)]] <- renderUI({
        numericInput((paste0("init1_1_", selectTab)), HTML("Loading Dose (mg): <br/><br/>"), value = controlFlow$currentDR$initial_dose*input$bw, min = 0, max = 30, step = 1)
      })
      # numericInput("init1_1_1", "Loading Dose (mg/kg):", value = controlFlow$currentDR$initial_dose, min = 0, max = 30, step = 1)
      updateNumericInput(session, paste0("amt1_1_",selectTab), label = "Maintenance Dose (mg):", value = controlFlow$currentDR$maintain_dose*input$bw)
    }else{
      output[[paste0("ld_", selectTab)]] <- renderUI({
        numericInput((paste0("init1_1_", selectTab)), "Loading Dose (mg/kg):", value = controlFlow$currentDR$initial_dose, min = 0, max = 30, step = 1)
      })
      updateNumericInput(session, paste0("amt1_1_",selectTab), label = "Maintenance Dose (mg/kg):", value = controlFlow$currentDR$maintain_dose)
    }
=======

    tabNo <- as.numeric(readr::parse_number(input$multipleDrugSelection))
    if(rvDrug$keep_track>=1){
      # Starting with the selected tab

      drugTable <- controlFlow$displayTable[controlFlow$displayTable$Name==input[[paste0("drugNameInput", tabNo)]],]
      controlFlow$drugTable[[tabNo]] <- drugTable
      pkParameter <- controlFlow$pkTable[controlFlow$pkTable$Name==input[[paste0("drugNameInput", tabNo)]],]
      pkOtherParameter <- controlFlow$pkOtherTable[controlFlow$pkOtherTable$Name==input[[paste0("drugNameInput", tabNo)]],]
      ecParameter <- controlFlow$icTable[controlFlow$icTable$Name==input[[paste0("drugNameInput", tabNo)]],]

      # 07/21: Make the rest parameters totally local; Avoid affecting the other drug tab
      vdss <- NA
      if(nrow(pkParameter)!=0){
        vdss <- pkParameter$volume_of_distribution[1]
        controlFlow$omega[[tabNo]][1] <- var(log(pkParameter$volume_of_distribution))
      }
      cl <- NA
      if(nrow(pkParameter)!=0){
        cl <- pkParameter$clearance[1]
        controlFlow$omega[[tabNo]][2] <- var(log(pkParameter$clearance))
      }
      if(all(is.na(controlFlow$omega[[tabNo]]))){
        controlFlow$omega[[tabNo]] <- c(0.2^2, 0.2^2)
      }
      fbio <- NA
      proteinBinding <- NA
      if(nrow(pkOtherParameter)!=0){
        fbio <- pkOtherParameter$Bioavailability[1]
        proteinBinding <- pkOtherParameter$Protein_binding[1]
      }

      updateNumericInput(session = session, inputId = paste0("vdss",tabNo), value = vdss)
      updateNumericInput(session = session, inputId = paste0("cl",tabNo), value = cl)
      updateNumericInput(session = session, inputId = paste0("FBio",tabNo), value = fbio)
      updateNumericInput(session = session, inputId = paste0("proteinBinding",tabNo), value = proteinBinding)
      #update the pk/pd parameters
      choiceList <- c(50000)
      ecParameter <- ecParameter[((ecParameter$standard_type=='EC50'|ecParameter$standard_type=='IC50') & ecParameter$Name==input[[paste0("drugNameInput", tabNo)]] & ecParameter$standard_units == 'nM'),]
      ecParameter <- na.omit(ecParameter)

      if(nrow(ecParameter)!=0){
        choiceList <- median(ecParameter$standard_value)
        ecParameter$value <- as.numeric(ecParameter$standard_value)*drugTable$full_MW[1]/1e3/1e3 # now is output EC50, with the unit mg
        #sanity check
        # if the ic50/ec50 is mu gram then it needs an extra 1e3
        for(i in 1:nrow(ecParameter)){
          if(grepl("ug", ecParameter[i,]$standard_units)){
            ecParameter[i,]$value <- ecParameter[i,]$standard_value/1e3
          }
        }

        controlFlow$ec50Hist[[tabNo]] <- ecParameter
        ecParameter$value <- ecParameter$value*(90/(100-90))^(sqrt(1)) # now is output EC90, with the unit mg
        controlFlow$ecHist[[tabNo]] <- ecParameter

        tempRange <- c()
        if(is.na(input$virusInput) || input$virusInput==""){
          tempRange[[1]] <- ecParameter
        }else{
          tempRange <- ecParameter %>% group_by(Virus) %>% group_split
        }

        tempStart <- c()
        tempEnd <- c()
        tempVirus <- c()
        for(z in 1:length(tempRange)){
          #change ec50 to ec90
          tempStart <- append(tempStart, min(tempRange[[z]]$value))
          tempEnd <- append(tempEnd, max(tempRange[[z]]$value))
          tempVirus <- append(tempVirus, unique(tempRange[[z]]$Virus))
        }

        dataRanges <- data.frame(
          from=tempStart,
          to=tempEnd,
          Virus = tempVirus
        )
        controlFlow$ecRecord[[tabNo]] <- dataRanges
      }else{
        controlFlow$ec50Hist[[tabNo]] <- data.frame(chembl_id = character(),
                                                    Name = character(),
                                                    standard_type = character(),
                                                    standard_value = double(), 
                                                    standard_units = character(),      
                                                    Virus = character(),                                            
                                                    Virus.Name = character(),   
                                                    value = double())
        controlFlow$ecHist[[tabNo]] <- data.frame(chembl_id = character(),
                                                  Name = character(),
                                                  standard_type = character(),
                                                  standard_value = double(), 
                                                  standard_units = character(),      
                                                  Virus = character(),                                            
                                                  Virus.Name = character(),   
                                                  value = double())
      }
      # updateNumericInput(inputId = 'ec50', session = session,value = choiceList)

      #Add the drug dosing regimen from the dataset 04-10-2025
      #The initial dosing regimen will be updated before selecting a drug
      controlFlow$currentDR[[tabNo]] <- controlFlow$refDR

      if(nrow(controlFlow$dosingRegimen)>0){
        tempDR <- controlFlow$dosingRegimen[controlFlow$dosingRegimen$Name == input[[paste0("drugNameInput",tabNo)]],]
        if(isTruthy(tempDR)){
          if(nrow(tempDR)<=0){
            # showNotification(paste("Warning: Recommended dosing regimen for ",  input[[paste0("drugNameInput",tabNo)]]," cannot be found. The default value has been filled."), duration = 15, type = "error", session = session)
            return()
          }
          #update the dosing regimen from the dataset
          controlFlow$currentDR[[tabNo]] <- data.frame(initial_dose = floor(max(tempDR$load.dose%>% as.numeric)/70.0),
                                              maintain_dose = floor(max(tempDR$main.dose%>% as.numeric)/70.0),
                                              dosing_interval = max(tempDR$dose.int),
                                              duration = max(tempDR$duration))
        }
        #update the new dosing regimen
        for (tabNo in 1:(rv$keep_track)){
          #update the dosing regimen
          updateNumericInput(inputId = paste0("init1_1_", tabNo), session = session,value = controlFlow$currentDR[[tabNo]]$initial_dose)
          updateNumericInput(inputId = paste0("D1_", tabNo), session = session,value = controlFlow$currentDR[[tabNo]]$duration)
          updateNumericInput(inputId = paste0("amt1_1_", tabNo), session = session,value = controlFlow$currentDR[[tabNo]]$maintain_dose)
          updateNumericInput(inputId = paste0("ii1_", tabNo), session = session,value = controlFlow$currentDR[[tabNo]]$dosing_interval)
        }
      }

      # Check the model switch if the drug change
      if(isTruthy(input[[paste0("modelSwitch", tabNo)]])){
        if(input[[paste0("modelSwitch", tabNo)]] == TRUE){
          
          presentList <- controlFlow$popModel[controlFlow$popModel$drug ==input[[paste0("drugNameInput",tabNo)]], ]
          updateSelectizeInput(session = session, inputId = paste0('modelSelection', tabNo), choices = c("Select Model"="", presentList$file_name),server = TRUE)
        }
      }

    } # end of the first if input$drugNameInput != input$virusInput

>>>>>>> 49c3c88c088bc17869ee66699cb4de08a1580890
    
  },ignoreInit = TRUE)
  
  # This modelSwitch is only available for all drug tabs
  observeEvent(eventExpr = {
    buttons <- paste0("modelSwitch",1:rvDrug$keep_track)
    list_of_buttons = NULL
    for(var in buttons) {
      list_of_buttons <- append(list_of_buttons, input[[var]])
    }
    list_of_buttons
  }, {
    tabNo <- as.numeric(readr::parse_number(input$multipleDrugSelection))

    if(input[[paste0("modelSwitch", tabNo)]] == FALSE){
      if(input[[paste0("drugNameInput", tabNo)]] != input$virusInput){
        drugTable <- controlFlow$displayTable[controlFlow$displayTable$Name==input[[paste0("drugNameInput", tabNo)]],]
        pkParameter <- controlFlow$pkTable[controlFlow$pkTable$Name==input[[paste0("drugNameInput", tabNo)]],]
        pkOtherParameter <- controlFlow$pkOtherTable[controlFlow$pkOtherTable$Name==input[[paste0("drugNameInput", tabNo)]],]
        ecParameter <- controlFlow$icTable[controlFlow$icTable$Name==input[[paste0("drugNameInput", tabNo)]],]
        
        vdss <- NA
        if(nrow(pkParameter)!=0){
          vdss <- pkParameter$volume_of_distribution[1]
          controlFlow$omega[[tabNo]][1] <- var(log(pkParameter$volume_of_distribution))
        }
        cl <- NA
        if(nrow(pkParameter)!=0){
          cl <- pkParameter$clearance[1]
          controlFlow$omega[[tabNo]][2] <- var(log(pkParameter$clearance))
        }
        if(all(is.na(controlFlow$omega[[tabNo]]))){
          controlFlow$omega[[tabNo]] <- c(0.2^2, 0.2^2)
        }
        fbio <- NA
        proteinBinding <- NA
        if(nrow(pkOtherParameter)!=0){
          fbio <- pkOtherParameter$Bioavailability[1]
          proteinBinding <- pkOtherParameter$Protein_binding[1]
        }
        
        updateNumericInput(session = session, inputId = paste0("vdss", tabNo), value = vdss)
        updateNumericInput(session = session, inputId = paste0("cl", tabNo), value = cl)
        updateNumericInput(session = session, inputId = paste0("FBio", tabNo), value = fbio)
        updateNumericInput(session = session, inputId = paste0("proteinBinding", tabNo), value = proteinBinding)
        #update the pk/pd parameters
        choiceList <- c(50000)
        ecParameter <- ecParameter[((ecParameter$standard_type=='EC50'|ecParameter$standard_type=='IC50') & ecParameter$Name==input$drugNameInput & ecParameter$standard_units == 'nM'),]
        ecParameter <- na.omit(ecParameter)
        
        if(nrow(ecParameter)!=0){
          choiceList <- median(ecParameter$standard_value)
          # choiceList <- exp(mean(log(ecParameter$standard_value)))
          
          ecParameter$value <- as.numeric(ecParameter$standard_value)*drugTable$full_MW[1]/1e3/1e3*(90/(100-90))^(sqrt(1)) # now is output EC90, with the unit mg
          #sanity check
          for(i in 1:nrow(ecParameter)){
            if(grepl("ug", ecParameter[i,]$standard_units)){
              ecParameter[i,]$value <- ecParameter[i,]$standard_value/1e3 # with the unit mg
            }
          }
          tempRange <- c()
          if(is.na(input$virusInput) || input$virusInput==""){
            tempRange[[1]] <- ecParameter
          }else{
            tempRange <- ecParameter %>% group_by(Virus) %>% group_split
          }
          
          tempStart <- c()
          tempEnd <- c()
          tempVirus <- c()
          for(z in 1:length(tempRange)){
            #change ec50 to ec90
            tempStart <- append(tempStart, min(tempRange[[z]]$value))
            tempEnd <- append(tempEnd, max(tempRange[[z]]$value))
            tempVirus <- append(tempVirus, unique(tempRange[[z]]$Virus))
          }
          
          dataRanges <- data.frame(
            from=tempStart,
            to=tempEnd,
            Virus = tempVirus
          )
          controlFlow$ecRecord[[1]] <- dataRanges #the variable name needs to be updated
        }
        updateNumericInput(inputId = 'ec50', session = session,value = choiceList)
        
      }
    }
    # else{
    #   # modName <- paste0("./Model/mod_", input[[paste0("modelSelectPanel", tabNo)]],".R")
    #   # if(modName!="./Model/mod_.R"){
    #   #   source(modName)
    #   # }else{
    #   #   return()
    #   # }
    #   
    #   # if(exists("mod_params") && exists("mod_meta")){
    #   #   #If the user selected the drug and the corresponding Model, then he supposes not to modify the model
    #   #   # updateSelectizeInput(session, inputId = 'drugNameInput', selected = toupper(mod_meta$drug))
    #   #   # updateNumericInput(session, inputId = "FBio",value = as.numeric(mod_params$theta[["tv.ka"]])) # [1] is the oral absorption
    #   #   updateNumericInput(session, inputId = paste0("cl", tabNo),value = as.numeric(mod_params$theta[["tv.CL"]])) #clearance
    #   #   updateNumericInput(session, inputId = paste0("vdss", tabNo),value = as.numeric(mod_params$theta[["tv.Vc"]])) #volume of distribution
    #   # }
    # }
  }, ignoreInit = TRUE)
  
  observeEvent(eventExpr = {
    buttons <- paste0("modelSelection",1:rvDrug$keep_track)
    list_of_buttons = NULL
    for(var in buttons) {
      list_of_buttons <- append(list_of_buttons, input[[var]])
    }
    list_of_buttons
  }, {
    tabNo <- as.numeric(readr::parse_number(input$multipleDrugSelection))
    
    if(input[[paste0("modelSwitch", tabNo)]]==FALSE){
      return()
    }
    modName <- paste0("./Model/mod_", input[[paste0('modelSelection', tabNo)]],".R")
    modName <- gsub(" ", "", modName)  
    if(modName!="./Model/mod_.R"){
      source(modName)
      tempMod <- c()
      tempMod$mod_meta <- mod_meta
      tempMod$mod_params <- mod_params
      tempMod$mod_settings <- mod_settings
      tempMod$mod_unit <- mod_unit
      controlFlow$loadModel[[tabNo]] <- tempMod
    }else{
      return()
    }
    
    if(exists("mod_params") && exists("mod_meta")){
      #If the user selected the drug and the corresponding Model, then he supposes not to modify the model
      selectOption <- switch(controlFlow$loadModel[[tabNo]]$mod_meta$route, "Oral" = "Oral", "IV" = "IV Bolus", "Oral and IV" = c("IV Bolus", "Oral"))
      updateSelectizeInput(session = session, paste0("administrationRouteSelection", tabNo), choices = selectOption, selected = selectOption[1])

      output$covariateList <- renderUI({
        controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name
      })
    }
    
    controlFlow$covariateList <- append(controlFlow$covariateList, unlist(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name))
    controlFlow$covariateList <- unique(controlFlow$covariateList)
    
    output$covariateList <- renderUI({
      tempCov <- controlFlow$covariateRef[controlFlow$covariateRef$UniqueCov %in% controlFlow$covariateList,]
      tempCov <- tempCov[tempCov$StandardCov != "BW",] # get rid of the body weight as it will be there
      tempCov <- tempCov[!duplicated(tempCov$StandardName), ]
      tempCov <- lapply(1:nrow(tempCov), function(p) {
        num_input <- c()
        if(isTruthy(as.numeric(tempCov$StandardValue[p]))){
          if(isTruthy(tempCov$StandardUnit[p])){
            num_input <- numericInput(
              inputId = paste0(tempCov$StandardName[p], tabNo),
              label = paste0(tempCov$StandardName[p]," (",  tempCov$StandardUnit[p],")"),
              value = as.numeric(tempCov$StandardValue[p]),
              min = 1,
              max = as.numeric(tempCov$StandardValue[p])*10
            )
          }else{
            num_input <- numericInput(
              inputId = paste0(tempCov$StandardName[p], tabNo),
              label = paste0(tempCov$StandardName[p]),
              value = as.numeric(tempCov$StandardValue[p]),
              min = 1,
              max = as.numeric(tempCov$StandardValue[p])*10
            )
          }
          
        }else{
          if(isTruthy(tempCov$StandardUnit[p])){
            num_input <- textInput(
              inputId = paste0(tempCov$StandardName[p], tabNo),
              label = paste0(tempCov$StandardName[p]," (",  tempCov$StandardUnit[p],")"),
              value = (tempCov$StandardValue[p])
            )
          }else{
            num_input <- textInput(
              inputId = paste0(tempCov$StandardName[p], tabNo),
              label = paste0(tempCov$StandardName[p]),
              value = (tempCov$StandardValue[p])
            )
          }
        }
        # num_input$children[[2]]$attribs$disabled <- "disabled"
        return(num_input)
      })
      
      nCov <- length(tempCov)
      n_halfCov <- ceiling(nCov / 2)
      covList <- tagList()
      if(nCov!=0){
        if(nCov == 1){
          covList <- tagList(
            
            br(),
            fluidRow(
              column(12,
                     HTML("<b style='margin-left: 15px;margin-top: 15px;margin-bottom: -20px;'>Model Covariates: </b>")

              )
            ),
            fluidRow(
              column(6, tempCov[1:n_halfCov])
            )
          )
        }else{
          covList <- tagList(
            
            br(),
            fluidRow(
              column(12,
                     HTML("<b style='margin-left: 15px;margin-top: 15px;margin-bottom: -20px;'>Model Covariates: </b>")

              )
            ),
            fluidRow(
              column(6, tempCov[1:n_halfCov]),      # First half in left column
              column(6, tempCov[(n_halfCov+1):nCov])   # Second half in right column
            )
          )
        }
        
      }
      return(tagList(c(covList)))
    })
    
  }, ignoreInit = TRUE)
  
  # show model detail button listener
  observeEvent(eventExpr = {
    buttons <- paste0("showModelDetail",1:rvDrug$keep_track)
    list_of_buttons = NULL
    for(var in buttons) {
      list_of_buttons <- append(list_of_buttons, input[[var]])
    }
    list_of_buttons
  }, {
    tabNo <- as.numeric(readr::parse_number(input$multipleDrugSelection))
    # 0818: quick solution for stopping listening to delay drug tab

    if(controlFlow$currentDrugTab == tabNo || triggers$removeDrug == TRUE){
      controlFlow$currentDrugTab <- 0
      triggers$removeDrug <- FALSE
      return()
    }
    
    if(input[[paste0("modelSwitch", tabNo)]]==FALSE){
      return()
    }
    if(input[[paste0('modelSelection', tabNo)]] != ""){
      showModal(modalDialog(
        title = "Model Details",
        # Dynamically generate numericInput fields
        uiOutput(paste0("param_inputs", tabNo)), # Current modal is unique and 
        footer = tagList(
          modalButton("Cancel"),
          actionButton("submit_params", "Submit")
        ),
        easyClose = TRUE,size = "l"
      ))
      
    }
    
    
    # Render numeric inputs
    output[[paste0("param_inputs", tabNo)]]<- renderUI({

      tempUI <- lapply(names(controlFlow$loadModel[[tabNo]]$mod_params$theta), function(p) {
        if(controlFlow$loadModel[[tabNo]]$mod_unit[[p]] == ""){
          numericInput(
            inputId = paste0(p, tabNo),
            label = paste0(p),
            value = controlFlow$loadModel[[tabNo]]$mod_params$theta[[p]],
            min = 1,
            max = controlFlow$loadModel[[tabNo]]$mod_params$theta[[p]]*10
          )
        }else{
          numericInput(
            inputId = paste0(p, tabNo),
            label = paste0(p, " (",  controlFlow$loadModel[[tabNo]]$mod_unit[[p]],")"),
            value = controlFlow$loadModel[[tabNo]]$mod_params$theta[[p]],
            min = 1,
            max = controlFlow$loadModel[[tabNo]]$mod_params$theta[[p]]*10
          )
        }

      })
      tempCov <- lapply(1:length(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name), function(p) {
        num_input <- c()
        if(isTruthy(as.numeric(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$normalization[p]))){
          if(isTruthy(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$unit[p])){
            num_input <- numericInput(
              inputId = paste0(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name[p], tabNo),
              label = paste0(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name[p]," (",  controlFlow$loadModel[[tabNo]]$mod_settings$covariate$unit[p],")"),
              value = as.numeric(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$normalization[p]),
              min = 1,
              max = as.numeric(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$normalization[p])*10
            )
          }else{
            num_input <- numericInput(
              inputId = paste0(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name[p], tabNo),
              label = paste0(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name[p]),
              value = as.numeric(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$normalization[p]),
              min = 1,
              max = as.numeric(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$normalization[p])*10
            )
          }
          
        }else{
          if(isTruthy(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$unit[p])){
            num_input <- textInput(
              inputId = paste0(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name[p], tabNo),
              label = paste0(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name[p]," (",  controlFlow$loadModel[[tabNo]]$mod_settings$covariate$unit[p],")"),
              value = (controlFlow$loadModel[[tabNo]]$mod_settings$covariate$normalization[p])
            )
          }else{
            num_input <- textInput(
              inputId = paste0(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name[p], tabNo),
              label = paste0(controlFlow$loadModel[[tabNo]]$mod_settings$covariate$name[p]),
              value = (controlFlow$loadModel[[tabNo]]$mod_settings$covariate$normalization[p])
            )
          }
        }
        num_input$children[[2]]$attribs$disabled <- "disabled"
        return(num_input)
      })
      n <- length(tempUI)
      n_half <- ceiling(n / 2)
      
      nCov <- length(tempCov)
      n_halfCov <- ceiling(nCov / 2)
      fixList <- tagList()
      covList <- tagList()
      # Dynamically show the model description
      fixList <- tagList(
        fluidRow(
          column(12,
                 h5("Model Description"),
                 # h6(paste("This model describes using", controlFlow$loadModel[[tabNo]]$mod_meta$drug,"for",controlFlow$loadModel[[tabNo]]$mod_meta$population))
                 h6(controlFlow$loadModel[[tabNo]]$mod_meta$description)
                 )
        ),
        hr(),
        fluidRow(
          column(12,
                 h5("Model Parameter")
                 
          )
        ),
        fluidRow(
          column(6, tempUI[1:n_half]),      # First half in left column
          column(6, tempUI[(n_half+1):n])   # Second half in right column
        )
      )
      if(nCov!=0){
        if(nCov == 1){
          covList <- tagList(
            
            hr(),
            fluidRow(
              column(12,
                     h5("Covariate Parameter")
                     
              )
            ),
            fluidRow(
              column(6, tempCov[1:n_halfCov])
            )
          )
        }else{
          covList <- tagList(
            
            hr(),
            fluidRow(
              column(12,
                     h5("Covariate Parameter")
                     
              )
            ),
            fluidRow(
              column(6, tempCov[1:n_halfCov]),      # First half in left column
              column(6, tempCov[(n_halfCov+1):nCov])   # Second half in right column
            )
          )
        }
        
      }
      return(tagList(c(fixList, covList)))
     
    })
  }, ignoreInit = TRUE)
  # This is only for the modal Cancel button
  observeEvent(input$Cancel, {
    removeModal()
  })
  observeEvent(input$submit_params, {

    tabNo <- as.numeric(readr::parse_number(input$multipleDrugSelection))

    # Collect values from each numeric input
    values <- lapply(names(controlFlow$loadModel[[tabNo]]$mod_params$theta), function(p){
      controlFlow$loadModel[[tabNo]]$mod_params$theta[[p]] <- input[[paste0(p, tabNo)]]
    })

    showNotification(paste("Notification: The parameter of ",input[[paste0('modelSelection', tabNo)]]," has changed."), duration = 15, type = "message", session = session)

    removeModal()
  })

  # Add button of Dosing Regimen for the PKPD Simulation control
  observeEvent(input$addDosingRegimen, {

    tabNo <- rv$keep_track+1
    if(tabNo>5){
      showNotification("Warning: The maximum number of treatment plan is 5.", duration = 15, type = "warning", session = session)
      return()
    }

    insertTab(inputId = "dosePanel",
              tab = tabPanel(paste("Treatment", tabNo),
                             fluidRow(
                               column(12,
                                      prettySwitch(paste0("doseControl_", tabNo),label = "Dosing per Body Weight",value = TRUE,status = "primary",fill = TRUE),
                                      selectizeInput(paste0("drugControl_", tabNo), label = "Dosing Drug", choices = NULL,
                                                     options = list(placeholder = "Select Drug"))
                               )
                             ),
                             fluidRow(
                               column(6,
                                      uiOutput((paste0("ld_", tabNo))),
                                      numericInput((paste0("D1_", tabNo)),"Duration (day):",min = 1, max = 6, value = controlFlow$currentDR[[1]]$duration,step = 1),
                                      numericInput((paste0("Delay1_", tabNo)),"Delay (day):",min = 0, max = 6, value = 0,step = 1)
                               )
                               ,column(6,
                                      numericInput((paste0("amt1_1_", tabNo)),"Maintenance Dose (mg/kg):", min = 0, max = 30, value = controlFlow$currentDR[[1]]$maintain_dose, step = 1),
                                      numericInput((paste0("ii1_", tabNo)),"Dosing Interval (h):",min = 1, max = 24,value=controlFlow$currentDR[[1]]$dosing_interval, step=1)
                               )
                             )
              ),
              target = paste("Treatment", tabNo-1),
              position = "after",
              select = TRUE,
              session = session)

    rv$keep_track <- rv$keep_track+1
    #update the selection in the clinical trial regimen selection
    updateSelectizeInput(session = session, inputId = 'treatmentSelectionCT', choices = paste0("Treatment ", 1:rv$keep_track), selected = "Treatment 1")
    updateSelectizeInput(session = session, inputId = 'treatmentSelectionPower', choices = paste0("Treatment ", 1:rv$keep_track), selected = "Treatment 1")
    updateSelectizeInput(session = session, inputId = 'controlSelectionCT', choices = c("No Treatment", paste0("Treatment ", 1:rv$keep_track)), selected = "No Treatment")
    updateSelectizeInput(session = session, inputId = 'controlSelectionPower', choices = c("No Treatment", paste0("Treatment ", 1:rv$keep_track)), selected = "No Treatment")
    
    flat_drug <- unlist(lapply(1:rvDrug$keep_track, function(x){return(input[[paste0("drugNameInput", x)]])}), recursive = FALSE)
    lapply(1:rv$keep_track, function(x){
      updateSelectizeInput(inputId = paste0('drugControl_', x), session = session,choices = paste0("Drug ", 1:rvDrug$keep_track, ": ", flat_drug),server = TRUE)
    })
  })
  observeEvent(input$controlSelectionCT, {
    if(input$controlSelectionCT != "No Treatment"){
      tempList <- 1:rv$keep_track
      tempNo <- as.numeric(readr::parse_number(input$controlSelectionCT))
      
      tempList <- tempList[tempList!=tempNo]
      if(length(tempList) == 0){
        showNotification("Error: There are no available treatment plan.", duration = 15, type = "error", session = session)
        
        showModal(shiny::modalDialog(title = "Error:",h6("Treatment plan cannot be empty."),easyClose = TRUE, size = "l"))
        updateSelectizeInput(session = session, inputId = 'controlSelectionCT', choices = c("No Treatment", paste0("Treatment ", 1:rv$keep_track)), selected = "No Treatment")
        #Stop the confirmation
        return()
      }else{
        updateSelectizeInput(session = session, inputId = 'treatmentSelectionCT', choices = paste0("Treatment ", tempList), selected = paste0("Treatment ", tempList[1]))
      }
    }else{
      tempList <- 1:rv$keep_track
      updateSelectizeInput(session = session, inputId = 'treatmentSelectionCT', choices = paste0("Treatment ", tempList), selected = paste0("Treatment ", tempList[1]))
    }
  })
  observeEvent(input$controlSelectionPower, {
    if(input$controlSelectionPower != "No Treatment"){
      tempList <- 1:rv$keep_track
      tempNo <- as.numeric(readr::parse_number(input$controlSelectionPower))
      
      tempList <- tempList[tempList!=tempNo]
      if(length(tempList) == 0){
        showNotification("Error: There are no available treatment plan.", duration = 15, type = "error", session = session)
        
        showModal(shiny::modalDialog(title = "Error:",h6("Treatment plan cannot be empty."),easyClose = TRUE, size = "l"))
        updateSelectizeInput(session = session, inputId = 'controlSelectionPower', choices = c("No Treatment", paste0("Treatment ", 1:rv$keep_track)), selected = "No Treatment")
        #Stop the confirmation
        return()
      }else{
        updateSelectizeInput(session = session, inputId = 'treatmentSelectionPower', choices = paste0("Treatment ", tempList), selected = paste0("Treatment ", tempList[1]))
      }
      
    }else{
      tempList <- 1:rv$keep_track
      updateSelectizeInput(session = session, inputId = 'treatmentSelectionPower', choices = paste0("Treatment ", tempList), selected = paste0("Treatment ", tempList[1]))
    }
  })
  observeEvent(input$removeDosingRegimen, {

    tabNo <- rv$keep_track
    if(tabNo == 1){
      showNotification("Warning: The minimum number of treatment plan is 1.", duration = 15, type = "warning", session = session)
      return()
    }

    removeTab(inputId = "dosePanel",target = paste("Treatment", tabNo), session = session)

    rv$keep_track <- rv$keep_track-1
    #update the selection in the clinical trial regimen selection
    updateSelectizeInput(session = session, inputId = 'treatmentSelectionCT', choices = paste0("Treatment ", 1:rv$keep_track), selected = "Treatment 1")
    updateSelectizeInput(session = session, inputId = 'treatmentSelectionPower', choices = paste0("Treatment ", 1:rv$keep_track), selected = "Treatment 1")
  })

  observeEvent(eventExpr = {
    buttons <- paste0("drugNameInput",1:rvDrug$keep_track)
    list_of_buttons = NULL
    for(var in buttons) {
      list_of_buttons <- append(list_of_buttons, input[[var]])
    }
    list_of_buttons
  }, {
    #Update the model selection and the later drug selection in Treatment page
    tabNo <- as.numeric(readr::parse_number(input$multipleDrugSelection))
    if(input[[paste0("modelSwitch", tabNo)]]==TRUE){
      
      presentList <- controlFlow$popModel[controlFlow$popModel$drug ==input[[paste0("drugNameInput",tabNo)]], ]
      updateSelectizeInput(session = session, inputId = paste0('modelSelection', tabNo), choices = c("Select Model"="", presentList$file_name),server = TRUE)
    }
    
    flat_drug <- unlist(lapply(1:rvDrug$keep_track, function(x){return(input[[paste0("drugNameInput", x)]])}), recursive = FALSE)
    lapply(1:rv$keep_track, function(x){
      updateSelectizeInput(inputId = paste0('drugControl_', x), session = session,choices = paste0("Drug ", 1:rvDrug$keep_track, ": ", flat_drug),server = TRUE)
    })
  })
  
  # Add button for the PKPD Simulation control
  # Adding Drug id list here
  observeEvent(input$addDosingRegimenDrug, {

    tabNo <- rvDrug$keep_track+1
    if(tabNo>5){
      showNotification("Warning: The maximum number of drug selection is 5.", duration = 15, type = "warning", session = session)
      return()
    }
    #recor the tab beforehands, for stopping the unexpected model detail trigger
    controlFlow$currentDrugTab <- as.numeric(readr::parse_number(input$multipleDrugSelection))
    # controlFlow$currentDrugTab <- controlFlow$currentDrugTab+1
    insertTab(inputId = "multipleDrugSelection",
              tab = tabPanel(
                paste("Drug", tabNo),
                # Selection of the drug name, depending on the drug has been tested with the selected viral fmaily or virus
                # It will check the existence of the in-vitro EC50/90 from the PPP-db
                selectizeInput(inputId = paste0('drugNameInput', tabNo),
                               label = 'Drug Selection',
                               choices = c(""),
                               options = list(placeholder = "Select Drug")),
                # Control of the usage of the PopPK model library, depending on the combination of the drug and virus
                fluidRow(
                  # Switch UI to define whether using model library or not
                  column(width = 6,
                         prettySwitch(paste0("modelSwitch", tabNo),label = "Using Model Library",value = FALSE,status = "primary",fill = TRUE)%>% 
                           tooltip(., title = "Choose to use the population pharmacokinetic models for the selected drug.",
                                   placement = "left")
                  ),
                  # Dynamic UI based on "modelSwitch" to show the selected model one-liner in the modal dialogue. Depending on the "modelSelectionPanel"
                  column(6,
                         conditionalPanel(paste0("input.modelSwitch",tabNo," == true"), uiOutput(paste0("pkModelDetail", tabNo)))
                  )

                ),
                # Dynamic UI based on "modelSwitch" to select the PopPK model selection from the selected drug and virus combination.
                conditionalPanel(paste0("input.modelSwitch",tabNo," == true"), uiOutput(paste0("modelSelectPanel", tabNo))),
                # Selection of the administration route.
                selectInput(paste0("administrationRouteSelection", tabNo), "Route of Administration", choices = c("IV Bolus", "IV Infusion", "Oral"), selected = "IV Bolus"),
                conditionalPanel(paste0("input.modelSwitch",tabNo," == false"),
                                 # Dynamic section for the oral administration drug.
                                 uiOutput(paste0("oralPKParameter", tabNo)),
                                 # Selection of the clearance, protein binding, and volume of distribution.
                                 # These parameters are mandatory
                                 # 06/27: (Decision Point) Extra action point, if there is parameter value generated by QSR model, appearance on UI?
                                 fluidRow(
                                   column(6,
                                          numericInput(paste0("cl",tabNo), HTML("Clearance (L/h): <br/><br/>"), 13, min = 1e-10, max = 1100)%>% 
                                            tooltip(., title = "The whole‑body elimination rate of the selected drug is reported for a standard patient profile.",
                                                    placement = "left")
                                          ,numericInput(paste0("proteinBinding", tabNo), "Protein Binding (%):", 0, min = 0, max = 100)%>% 
                                            tooltip(., title = "The reversible attachment proportion of the selected drug to proteins in the plasma. Free drug is calculated as 100 - Protein Binding (%).",
                                                    placement = "left")
                                   ),
                                   column(6,
                                          numericInput(paste0("vdss", tabNo), "Volume of Distributions (L):", 0.84, min = 1e-10, max = 200)%>% 
                                            tooltip(., title = "The extent of the selected drug partitions into extravascular compartmental sites vs. remaining in the plasma compartment.",
                                                    placement = "left")
                                          
                                   )
                                 )
                ),
                
                hr(),
                selectizeInput(paste0("tissueSelection", tabNo), "Target Sites", choices = c("Plasma", "Lung", "Liver", "Kidney"), multiple = TRUE, selected = "Plasma")%>% 
                  tooltip(., title = "The available compartmental sites. The drug concentration of each site is scaled by its partition coefficient.",
                          placement = "left")
                ,br(),
                br()
              ),
              target = paste("Drug", tabNo-1),
              position = "after",
              select = TRUE,
              session = session)
    # updateTabsetPanel(session, "multipleDrugSelection", selected = paste("Drug", tabNo))
    rvDrug$keep_track <- rvDrug$keep_track+1

    # Update the drug when add new drug tab
    updateSelectizeInput(inputId = paste0('drugNameInput', tabNo), session = session,choices = c(sort(unique(controlFlow$displayTable$Name))),server = TRUE, selected = "")
    flat_drug <- unlist(lapply(1:rvDrug$keep_track, function(x){return(input[[paste0("drugNameInput", x)]])}), recursive = FALSE)
    lapply(1:rv$keep_track, function(x){
      updateSelectizeInput(inputId = paste0('drugControl_', x), session = session,choices = paste0("Drug ", 1:rvDrug$keep_track, ": ", flat_drug),server = TRUE)
    })
  })
  
  # 0825: add the new triggers function to prevent activate showModelDetail
  triggers <- reactiveValues(removeDrug = FALSE)
  observeEvent(input$removeDosingRegimenDrug, {
    triggers$removeDrug <- TRUE
    
    tabNo <- rvDrug$keep_track
    if(tabNo == 1){
      showNotification("Warning: The minimum number of drug selection is 1.", duration = 15, type = "warning", session = session)
      return()
    }
    # print(tabNo)
    # print(controlFlow$currentDrugTab)
    # if(controlFlow$currentDrugTab == tabNo){
    #   return()
    # }
    removeTab(inputId = "multipleDrugSelection",target = paste("Drug", tabNo), session = session)

    rvDrug$keep_track <- rvDrug$keep_track-1
    lapply(1:rv$keep_track, function(x){
      updateSelectizeInput(inputId = paste0('drugControl_', x), session = session,choices = paste("Drug", 1:rvDrug$keep_track),server = TRUE)
    })
  })

  ## All conditional Panel Input here
  output$pdTargetPanelEmpirical <- renderUI({
    tagList(
      column(12,
             fluidRow(
               selectizeInput("targetThreshold", label = "fT",
                              choices = c("50%" = 0.5, "60%" = 0.6, "70%" = 0.7, "80%" = 0.8, "90%" = 0.9),width = "47%"),
               strong(h6(HTML(paste("<br/><br/><br/> ≥")))),
               selectizeInput("targetEC", label = "PD Parameter",
                              choices = c("EC50", "EC90"),selected = "EC50", width = "50%")

             )
      )
    )
  })
  output$pdTargetPanelMechanistic <- renderUI({
    tagList(
      fluidRow(
        column(12,
               selectizeInput("pdViralDynamicSelection", label = "Viral Dynamics Selection", choice = controlFlow$vdList, selected = controlFlow$vdList[1])
        )
      ),
      fluidRow(
        column(12,
               fluidRow(
                 column(6,
                        numericInput("viralLoad", label = "Initial Virus Number",value = 3e3,min = 1,max = 1e12, step = 1e1)
                 ),
                 column(6,
                        numericInput("cellNumber", label = "Initial Cell Number",value = 1e7,min = 1,max = 1e12, step = 1e1)
                 )
               )
        )
      ),
      column(12,
             fluidRow(
               column(6,
                      numericInput("thresholdVirus", label = "Reference Viral Load", value = 1e5)
               ),
               column(6,
                      numericInput("virusScaling", label = "EC50 Scaling Factor", value = 1)
               )
             )
      )
    )
  })
  # The listener of the model selection panel.
  # When the model switch turns true, this will be used to show the selection in the list.
  # If there is no model, the list will be empty.
  # 0822: Gather the covariate list based on the modelSwitch selection
  observeEvent(eventExpr = {
    buttons <- paste0("modelSwitch",1:rvDrug$keep_track)
    list_of_buttons = NULL
    for(var in buttons) {
      list_of_buttons <- append(list_of_buttons, input[[var]])
    }
    list_of_buttons
  },{
    tabNo <- as.numeric(readr::parse_number(input$multipleDrugSelection))
    
    if(input[[paste0("modelSwitch", tabNo)]]){
      
      presentList <- controlFlow$popModel[controlFlow$popModel$drug ==input[[paste0("drugNameInput",tabNo)]], ]
      output[[paste0("modelSelectPanel", tabNo)]] <- renderUI({
        tagList(
          fluidRow(
            column(12,
                   selectizeInput(inputId = paste0('modelSelection', tabNo),
                                  width = "100%",
                                  multiple = FALSE,
                                  label = 'Model Library',
                                  choices = c("Select Model"="", presentList$file_name)
                   )
            )
          )

        )
      })
      output[[paste0("pkModelDetail", tabNo)]] <- renderUI({
        
        tagList(
          fluidRow(
            column(width = 12,
                   actionButton(inputId = paste0("showModelDetail", tabNo), label = "Model Details", icon = tags$i(class = "fa-solid fa-plus"),
                                style="color: #fff; background-color: #001158; border-color: #001158"
                                , class = 'rightAlign')
            )
          )
        )
      })
    }else{
      updateSelectizeInput(session, paste0("administrationRouteSelection", tabNo), choices = c("IV Bolus", "IV Infusion", "Oral"), selected = "IV Bolus")
    }

  }, ignoreInit = TRUE)
  
  # 07/29: Later for the administration route to oral
  observeEvent(eventExpr = {
    buttons <- paste0("administrationRouteSelection",1:rvDrug$keep_track)
    list_of_buttons = NULL
    for(var in buttons) {
      list_of_buttons <- append(list_of_buttons, input[[var]])
    }
    list_of_buttons
  }, {
    tabNo <- as.numeric(readr::parse_number(input$multipleDrugSelection))

    if(input[[paste0("administrationRouteSelection", tabNo)]] == "Oral"){
      output[[paste0("oralPKParameter", tabNo)]] <- renderUI({
        tagList(
          fluidRow(
            column(6,
                   numericInput(paste0("FBio", tabNo), HTML(paste("Bioavailability (%): <br/><br/>")), controlFlow$fbio, min = 0, max = 100)
            ),
            column(6,
                   numericInput(paste0("ka", tabNo), "Absorption Rate constant (/h):", NA, min = 0, max = 1)
            )
          )
        )
      })
    }else{
      output[[paste0("oralPKParameter", tabNo)]] <- renderUI({NULL})
    }
  })

  observeEvent(input$submitPara,{
    updateTabsetPanel(
      session = session,
      inputId = "displayMain",
      selected = "Summary Board"
    )
    if(input$virusFamilyInput==""){
      showNotification("Error: Virus Family is missing.", duration = 15, type = "error", session = session)

      showModal(shiny::modalDialog(title = "Error:",h6("Virus Family needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    tabNo <- as.numeric(readr::parse_number(input$multipleDrugSelection))
    
    flat_vd <- unlist(lapply(1:rvDrug$keep_track, function(x){if(input[[paste0("modelSwitch", x)]] == FALSE) input[[paste0("vdss",x)]]%>%is.numeric else{return(TRUE)}}), recursive = FALSE)
    flat_cl <- unlist(lapply(1:rvDrug$keep_track, function(x){if(input[[paste0("modelSwitch", x)]] == FALSE) input[[paste0("cl",x)]]%>%is.numeric else{return(TRUE)}}), recursive = FALSE)
    flat_vdna <- unlist(lapply(1:rvDrug$keep_track, function(x){if(input[[paste0("modelSwitch", x)]] == FALSE) input[[paste0("vdss",x)]]%>%is.na else{return(TRUE)}}), recursive = FALSE)
    flat_clna <- unlist(lapply(1:rvDrug$keep_track, function(x){if(input[[paste0("modelSwitch", x)]] == FALSE) input[[paste0("cl",x)]]%>%is.na else{return(TRUE)}}), recursive = FALSE)
    if(!(any(c(flat_vd, flat_cl)))||any(is.na(c(flat_vdna, flat_clna)))){
      
      showNotification("Error: Volume of Distribution or Clearance is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Volume of Distribution or Clearance need to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }

    flat_ecHist <- unlist(lapply(controlFlow$ec50Hist, nrow), recursive = FALSE)
    if(any(flat_ecHist == 0)){
      showNotification("Error: EC50 of the selected drug is missing.", duration = 15, type = "error", session = session)

      showModal(shiny::modalDialog(title = "Error:",h6(paste("The EC50 of Drug ", paste(which(flat_ecHist == 0),sep = ","),":",
                                                             input[[paste0("drugNameInput", as.numeric(readr::parse_number(input[[paste0("drugControl_", tabNo)]])))]]," needs to be provided.")),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }

    # 07/22: Model check implementation later;
    if(input[[paste0("modelSwitch", tabNo)]] == TRUE && input[[paste0('modelSelection', tabNo)]] == ""){
      showNotification("Error: PK/PD model is missing.", duration = 15, type = "error", session = session)

      showModal(shiny::modalDialog(title = "Error:",h6("A model needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }

    # check of PD selection UI
    if(!isTruthy(input$targetEC)){
      showNotification("Error: PD parameters are missing. Please check your Pharmacodynamics panel.", duration = 15, type = "error", session = session)

      showModal(shiny::modalDialog(title = "Error:",h6("Pharmacodynamical parameters need to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    # check of loading dose UI
    if(!isTruthy(input$'init1_1_1')){
      showNotification("Error: Loading dose is missing. Please check your Treatment panel.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Loading dose needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }

    # force to show the Regimen tab
    showTab(inputId = "displayMain", target = "Treatment 1")
    # modal busy block the main panel
    show_modal_progress_line(color = "#001158")
    
    # 0806: Implement the parameter to isolate the input
    controlFlow$drugRecord <- lapply(1:rvDrug$keep_track, function(drugNo){
      tempDrug <- c()
      tempDrug$drug <- input[[paste0("drugNameInput", drugNo)]]
      tempDrug$modelSwitch <- input[[paste0("modelSwitch", drugNo)]]
      if(tempDrug$modelSwitch == FALSE){
        tempDrug$fu <- 1-input[[paste0("proteinBinding", drugNo)]]/100 #free fragment
        tempDrug$FBio <- input[[paste0("FBio", drugNo)]]/100
        tempDrug$Vd <- input[[paste0("vdss", drugNo)]]* (input$bw/70)     # L; only for DrugBank and also times kg or not
        tempDrug$CL <- input[[paste0("cl", drugNo)]]  * (input$bw/70)^0.75   # L/hr
      }else{
        tempDrug$modelName <- input[[paste0("modelSelection", drugNo)]]
      }
      tempDrug$siteSelection <- input[[paste0("tissueSelection", drugNo)]]
      return(tempDrug)
    })
# print(controlFlow$drugRecord)
    controlFlow$treatmentRecord <- lapply(1:rv$keep_track, function(drugNo){
      tempDrug <- c()
      tempDrug$doseSwitch <- input[[paste0("doseControl_", drugNo)]]
      tempDrug$drugSelect <- as.numeric(readr::parse_number(input[[paste0("drugControl_", drugNo)]])) # extract the number and use it to capture the drugRecord
      if(tempDrug$doseSwitch == TRUE){
        tempDrug$ld <- input[[paste0("init1_1_", drugNo)]]*input$bw #free fragment
        tempDrug$md <- input[[paste0("amt1_1_", drugNo)]]*input$bw
      }else{
        tempDrug$ld <- input[[paste0("init1_1_", drugNo)]] #free fragment
        tempDrug$md <- input[[paste0("amt1_1_", drugNo)]]
      }
      tempDrug$duration <- input[[paste0("D1_", drugNo)]]+input[[paste0("Delay1_", drugNo)]]
      tempDrug$interval <- input[[paste0("ii1_", drugNo)]]
      tempDrug$Delay <- input[[paste0("Delay1_", drugNo)]]
      return(tempDrug)
    })
# print(controlFlow$treatmentRecord)
    
    # set up the output tabSetPanel: displayMain
    # and generate the simulation results
    controlFlow$ecSelect <- input$targetEC
    if((rv$keep_track) >= 1){
      #remove all tabs before
      if(rv$current_tab>1){
        for (tabNo in 2:rv$current_tab){
          removeTab(inputId = "displayMain",target = paste("Treatment", tabNo), session = session)
        }
      }
      tempLocal <- c()
      if(rv$keep_track>1) for (tabNo in 2:(rv$keep_track)){
        insertTab(inputId = "displayMain",
                  tab = tabPanel(title = paste("Treatment", tabNo),
                                 br(),
                                 fluidRow(
                                   box(width = 12,collapsible = FALSE,title = "Pharmacokinetics",
                                       status = "navy",
                                       solidHeader = TRUE,
                                       fluidRow(
                                         column(7,
                                                plotOutput(paste0("PK", tabNo),height="350px")
                                         ),
                                         column(5,
                                                uiOutput(paste0("rltTableTitle", tabNo)),
                                                rHandsontableOutput(paste0("rltSummary", tabNo), height = "100px"),
                                                uiOutput(paste0("pkSummaryTitle", tabNo)),
                                                rHandsontableOutput(paste0("pkSummaryTable", tabNo), height = "150px")
                                         )
                                       )
                                   ),# end of Box 1
                                   box(width = 12,collapsible = FALSE,title = uiOutput(paste0("secondTitle", tabNo)),
                                       status = "olive",
                                       solidHeader = TRUE,
                                       fluidRow(
                                         column(7,
                                                uiOutput(paste0("PTAPlotTitle", tabNo)),
                                                plotOutput(paste0("PTASteady", tabNo),height="450px")
                                         ),
                                         column(5,
                                                uiOutput(paste0("minMaxPTATableTitle", tabNo)),
                                                rHandsontableOutput(paste0("minMaxPTATable", tabNo))
                                         )
                                       )
                                   )# end of Box 2
                                 )
                  ),
                  target = paste("Treatment", tabNo-1),
                  position = "after",
                  select = FALSE,
                  session = session)

      }# end of the for loop for rv tab
      rv$current_tab <- rv$keep_track
      resultRecord$result <- lapply(1:(rv$keep_track), function(tabNo){
        testDF <- c()
        tempLocal <- c()
        update_modal_progress(value = tabNo/3 / rv$keep_track)
        testDF <- pkpdSimulationDynamic(input,output,controlFlow, tabNo)
        update_modal_progress(value = tabNo*2/3 / rv$keep_track)
        virusExtra <- c()
        if(input$pdSelect == "Mechanistic model"){
          virusExtra <- pkpdSimulationViral(input,output,controlFlow, tabNo)
        }

        output[[paste0("rltTableTitle", tabNo)]] <- renderUI({tagList(
          # h6(paste("The selected drug is:", input[[paste0("drugNameInput", as.numeric(readr::parse_number(input[[paste0("drugControl_", tabNo)]])))]])),
          h6(paste("Table: Treatment summary")))})
        output[[paste0("rltSummary", tabNo)]] <- renderRHandsontable({
          rhandsontable(dosingRegimenTable(input, tabNo), width = "100%", readOnly = TRUE, rowHeaders = NULL) %>%
            hot_cols(colWidths = c(80, 100, 100, 100, 100,100))
        })
        output[[paste0("pkSummaryTitle", tabNo)]] <- renderUI({tagList(h6(paste("Table: Pharmacokinetic simulation summary")))})
        output[[paste0("pkSummaryTable", tabNo)]] <- renderRHandsontable({
          rhandsontable(testDF$c_table, width = "100%", readOnly = TRUE, rowHeaders = NULL) %>%
            hot_cols(colWidths = c(80, 100, 100, 100, 100,100))
        })
        if(length(unique(testDF$tissue_qt$Tissue)) == 1){
          showNotification(paste("Warning: The tissue partition coefficient for ",input[[paste0("drugNameInput", as.numeric(readr::parse_number(input[[paste0("drugControl_", tabNo)]])))]]," is missing."), duration = 15, type = "warning", session = session)
        }
        output[[paste0("PK", tabNo)]] <- renderPlot({pkVisualise(testDF, input$logControl, controlFlow$ecSelect)})
        if(input$pdSelect == "PTA"){
          output[[paste0("secondTitle", tabNo)]] <- renderUI({tagList(h5("Probability of Target Attainment"))})
          output[[paste0("PTAPlotTitle", tabNo)]] <- renderUI({tagList(h6("Figure: PTA based on the free drug plasma concentration"))})
          output[[paste0("PTASteady", tabNo)]] <- renderPlot({ptaVisualise(testDF, controlFlow)})
          output[[paste0("minMaxPTATableTitle", tabNo)]] <- renderUI({
            tagList(
              h6(paste("Table: Minimum/Maximum PTA corresponding to observed",controlFlow$ecSelect,"values"))
            )
          })
          output[[paste0("minMaxPTATable", tabNo)]] <- renderRHandsontable({
            rhandsontable(ptaTable(testDF, controlFlow), width = "100%", rowHeaders = NULL, readOnly = TRUE) %>%
              # hot_cols(c(1), halign='htLeft') %>%
              # hot_cols(c(2:6), halign='htRight') %>%
              hot_cols(colWidths = c(80,80,80,80,80, 120))
          })
        }
        # 0805: There is a bug triggered here. Need to check the server log.
        if(input$pdSelect == "Mechanistic model"){
          output[[paste0("secondTitle", tabNo)]] <- renderUI({tagList(h5("Viral Dynamics"))})
          output[[paste0("PTAPlotTitle", tabNo)]] <- renderUI({tagList(h6("Figure: Viral load based on the free drug plasma concentration"))})
          output[[paste0("PTASteady", tabNo)]] <- renderPlot({viralDynamicsVisualise(virusExtra, Threshold = input$thresholdVirus, timeLimit = virusExtra$timeLimit)})
          output[[paste0("minMaxPTATableTitle", tabNo)]] <- renderUI({tagList(h6(paste("Table: Viral load decline corresponding to the reference value", input$thresholdVirus,"")))})
          output[[paste0("minMaxPTATable", tabNo)]] <- renderRHandsontable({
            rhandsontable(virusExtra$viralTable, width = "100%", rowHeaders = NULL,readOnly = TRUE) %>%
              hot_cols(c(1:4), valign='htRight') %>%
              hot_cols(colWidths = c(90, 90, 100, 100,100,100))
          })
        }
        testDF$virusExtra <- virusExtra
        update_modal_progress(value = tabNo / rv$keep_track)
        return(testDF)
      })

    }
    

    #plot on the summary page
    output$summaryDisplay <- renderUI({NULL})
    summaryDF <- c()
    summaryDoseDF <- c()
    summaryPKDF <- c()
    # update_modal_progress(value = 75 / 100)
    
    for(i in 1:length(resultRecord$result)){
      tempDose <- dosingRegimenTable(input, i)

      summaryDoseDF <- rbind(summaryDoseDF, tempDose)
      if(input$pdSelect == "PTA"){
        tempDF <- resultRecord$result[[(i)]]$ptaMinMax
        tempDF$plan <- rep(paste("Treatment Plan", i), nrow(resultRecord$result[[(i)]]$ptaMinMax))
        tempDF$fill <- c("Max PTA", "Min PTA")
        tempDF <- as_tibble(tempDF)
        summaryDF <- rbind(summaryDF, tempDF)
        summaryPKDF <- rbind(summaryPKDF, cbind(data.frame(Treatment = i),
                                                data.frame(Drug = controlFlow$drugRecord[[controlFlow$treatmentRecord[[i]]$drugSelect]]$drug),
                                                resultRecord$result[[(i)]]$c_table))
      }
      if(input$pdSelect == "Mechanistic model"){
        summaryDF <- rbind(summaryDF, resultRecord$result[[(i)]]$virus_qt)
        summaryPKDF <- rbind(summaryPKDF, cbind(data.frame(Treatment = i),
                                                data.frame(Drug = controlFlow$drugRecord[[controlFlow$treatmentRecord[[i]]$drugSelect]]$drug),
                                                resultRecord$result[[(i)]]$virusExtra$viralTable))
      }

    }
    summaryDF <- as_tibble(summaryDF)
    summaryDoseDF <- as_tibble(summaryDoseDF)

    if(input$pdSelect == "PTA"){
      output[[paste0("summaryTitle")]] <- renderUI({tagList(h5("Summary of Probability of Target Attainment"))})
      output$summaryPlot <- renderPlot({
        ggplot(summaryDF, aes(x = plan, y = PTA, fill = fill)) +
          geom_col(width = 0.8, position = position_dodge(0.9)) +
          labs(x = "Treatment Plan",
               y = "PTA (%)") +
          ylim(0,100)+
          theme_bw() +
          scale_fill_brewer(palette = "Set2")+
          labs(fill = paste(controlFlow$ecSelect, "(mg/L)")) +
          theme(legend.position="bottom", legend.title = element_text(size = 12),legend.text = element_text(size = 12))+
          theme(axis.title.x = element_text(face = 'bold', size = 15),
                axis.title.y = element_text(face = 'bold', size = 15),
                axis.text.x = element_text(face = 'bold', size = 12, color = 'black'),
                axis.text.y = element_text(face = 'bold', size = 12, color = 'black'),
                strip.text.x = element_text(face = 'bold', size = 12))
      })
    }
    if(input$pdSelect == "Mechanistic model"){
      output[[paste0("summaryTitle")]] <- renderUI({tagList(h5("Summary of Mechanistic Model"))})
      viralAUCTable <- c()
      for(i in 1:length(resultRecord$result)){
        if(nrow(resultRecord$result[[(i)]]$virusExtra$AUC)>0){
          tempDF <- resultRecord$result[[(i)]]$virusExtra$AUC
          transposeDF <- tempDF
          # transposeDF <- data.frame(value = c(tempDF$'AUCss,24 (mg*h/L)',tempDF$'AUCss,tau (mg*h/L)'),
          #                           fill = c('AUCss,24','AUCss,tau'))
          tempDF <- cbind(data.frame(plan = paste0("Treatment ",i)), transposeDF)
          viralAUCTable <- rbind(viralAUCTable, tempDF)
        }
      }

      output$summaryPlot <- renderPlot({
        ggplot(viralAUCTable, aes(x = plan, y = qt_50)) +
          geom_col(width = 0.8, position = position_dodge(0.9)) +
          labs(x = "Treatment Plan",
               y = "Viral Load AUC") +
          scale_y_log10()+
          theme_bw() +
          scale_fill_brewer(palette = "Set2")+
          theme(legend.position="bottom", legend.title = element_text(size = 12),legend.text = element_text(size = 12))+
          theme(axis.title.x = element_text(face = 'bold', size = 15),
                axis.title.y = element_text(face = 'bold', size = 15),
                axis.text.x = element_text(face = 'bold', size = 12, color = 'black'),
                axis.text.y = element_text(face = 'bold', size = 12, color = 'black'),
                strip.text.x = element_text(face = 'bold', size = 12))
      })
    }

    output$summaryPanel <- renderUI({
      tagList(
        uiOutput("summaryPlanTitle"),
        rHandsontableOutput("summaryPlan"),br(),
        uiOutput("summaryPKTitle"),
        rHandsontableOutput("summaryPK")
      )
    })
    output$summaryPlanTitle <- renderUI({
      tagList(
        h6("Title: All treatment plan summary")
      )
    })
    output$summaryPlan <- renderRHandsontable({
      rhandsontable(summaryDoseDF, width = "100%", readOnly = TRUE, rowHeaders = NULL) %>%
        hot_cols(colWidths = c(80, 100, 100, 100, 100, 100)) %>%
        hot_table(highlightCol = FALSE, highlightRow = FALSE, stretchH = "none")
    })
    if(input$pdSelect == "PTA"){
      output$summaryPKTitle <- renderUI({
        tagList(
          h6("Title: Pharmacokinetics summary based on all treatment plans")
        )
      })
      output$summaryPK <- renderRHandsontable({
        rhandsontable(summaryPKDF, width = "100%", readOnly = TRUE, rowHeaders = NULL) %>%
          hot_cols(colWidths = c(80,100, 100, 100, 100, 100,100))
      })
    }
    if(input$pdSelect == "Mechanistic model"){
      output$summaryPKTitle <- renderUI({
        tagList(
          h6("Title: Viral dynamics summary based on all treatment plans")
        )
      })
      output$summaryPK <- renderRHandsontable({
        rhandsontable(summaryPKDF, width = "100%", readOnly = TRUE, rowHeaders = NULL) %>%
          hot_cols(colWidths = c(80, 100, 100, 100, 100,100))
      })
    }

    update_modal_progress(value = 100 / 100)
    # remove busy modal
    remove_modal_progress()
    # hide_spinner()
  })

  observeEvent(input$submitCT, {
    if(input$virusFamilyInput==""){
      showNotification("Error: Virus Family is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Virus Family needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    # 07/22: Model check implementation later;
    tabNo <- as.numeric(readr::parse_number(input$multipleDrugSelection))
    
    flat_vd <- unlist(lapply(1:rvDrug$keep_track, function(x){input[[paste0("vdss",x)]]%>%is.numeric}), recursive = FALSE)
    flat_cl <- unlist(lapply(1:rvDrug$keep_track, function(x){input[[paste0("cl",x)]]%>%is.numeric}), recursive = FALSE)
    flat_vdna <- unlist(lapply(1:rvDrug$keep_track, function(x){input[[paste0("vdss",x)]]%>%is.na}), recursive = FALSE)
    flat_clna <- unlist(lapply(1:rvDrug$keep_track, function(x){input[[paste0("cl",x)]]%>%is.na}), recursive = FALSE)
    if(!(any(c(flat_vd, flat_cl)))||
       any(is.na(c(flat_vdna, flat_clna)))){
      
      showNotification("Error: Volume of Distribution or Clearance is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Volume of Distribution or Clearance need to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    flat_ecHist <- unlist(lapply(controlFlow$ec50Hist, nrow), recursive = FALSE)
    if(any(flat_ecHist == 0)){
      showNotification("Error: EC50 of the selected drug is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6(paste("The EC50 of Drug ", paste(which(flat_ecHist == 0),sep = ","),":",
                                                             input[[paste0("drugNameInput", as.numeric(readr::parse_number(input[[paste0("drugControl_", tabNo)]])))]]," needs to be provided.")),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    if(input[[paste0("modelSwitch", tabNo)]] == TRUE && input[[paste0('modelSelection', tabNo)]] == ""){
      showNotification("Error: PK/PD model is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("A model needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    # check of PD selection UI
    if(!isTruthy(input$targetEC)){
      showNotification("Error: PD parameters are missing. Please check your Pharmacodynamics panel.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Pharmacodynamical parameters need to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    # check of loading dose UI
    if(!isTruthy(input$'init1_1_1')){
      showNotification("Error: Loading dose is missing. Please check your Treatment panel.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Loading dose needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    hideTab(inputId = "displayMain", target = "Treatment 1")
    if(rv$current_tab>1){
      for (tabNo in 2:rv$current_tab){
        hideTab(inputId = "displayMain", target = paste("Treatment", tabNo))
      }
    }
    # 0806: Implement the parameter to isolate the input
    controlFlow$drugRecord <- lapply(1:rvDrug$keep_track, function(drugNo){
      tempDrug <- c()
      tempDrug$drug <- input[[paste0("drugNameInput", drugNo)]]
      tempDrug$modelSwitch <- input[[paste0("modelSwitch", drugNo)]]
      if(tempDrug$modelSwitch == FALSE){
        tempDrug$fu <- 1-input[[paste0("proteinBinding", drugNo)]]/100 #free fragment
        tempDrug$FBio <- input[[paste0("FBio", drugNo)]]/100
        tempDrug$Vd <- input[[paste0("vdss", drugNo)]]* (input$bw/70)     # L; only for DrugBank and also times kg or not
        tempDrug$CL <- input[[paste0("cl", drugNo)]]  * (input$bw/70)^0.75   # L/hr
      }else{
        tempDrug$modelName <- input[[paste0("modelSelection", drugNo)]]
      }
      tempDrug$siteSelection <- input[[paste0("tissueSelection", drugNo)]]
      return(tempDrug)
    })
    # print(controlFlow$drugRecord)
    controlFlow$treatmentRecord <- lapply(1:rv$keep_track, function(drugNo){
      tempDrug <- c()
      tempDrug$doseSwitch <- input[[paste0("doseControl_", drugNo)]]
      tempDrug$drugSelect <- as.numeric(readr::parse_number(input[[paste0("drugControl_", drugNo)]])) # extract the number and use it to capture the drugRecord
      if(tempDrug$doseSwitch == TRUE){
        tempDrug$ld <- input[[paste0("init1_1_", drugNo)]]*input$bw #free fragment
        tempDrug$md <- input[[paste0("amt1_1_", drugNo)]]*input$bw
      }else{
        tempDrug$ld <- input[[paste0("init1_1_", drugNo)]] #free fragment
        tempDrug$md <- input[[paste0("amt1_1_", drugNo)]]
      }
      tempDrug$duration <- input[[paste0("D1_", drugNo)]]+input[[paste0("Delay1_", drugNo)]]
      tempDrug$interval <- input[[paste0("ii1_", drugNo)]]
      tempDrug$Delay <- input[[paste0("Delay1_", drugNo)]]
      return(tempDrug)
    })
    # print(controlFlow$treatmentRecord)
    
    rlt <- c() #rlt to record all estimated results
    if(!is.null(input$clinicalTrialSelect)){
      if(input$clinicalTrialSelect == 1){
        show_modal_progress_line(color = "#001158", text = "Searching sample size")

        meanTable <- c()
        powerTable <- c()
        displayTable <- c()
        timeLimit <- c()
        # number <- as.numeric(str_extract(input$treatmentSelectionCT, "\\d+\\.?\\d*"))
        treatmentList <- c(1:rv$keep_track)
        if(input$controlSelectionCT != "No Treatment"){
          treatmentList <- treatmentList[treatmentList != as.numeric(readr::parse_number(input$controlSelectionCT))]
        }
        for(i in treatmentList){
          rlt[[i]] <- suppressWarnings(
            simClinicalTrial(input, output, controlFlow, currentNo = i)
          )
          meanTable$Control <- c(round(as.numeric(rlt[[1]]$controlMean), digits = 4), round(as.numeric(rlt[[1]]$controlSD), digits = 4))
          meanTable[[paste0("Treatment", i)]] <- c(round(as.numeric(rlt[[i]]$treatmentMean), digits = 4), round(as.numeric(rlt[[i]]$treatmentSD, digits = 4)))
          
          powerTable[[paste0("Treatment", i)]] <- c(paste0(round(as.numeric(rlt[[i]]$effectSize$estimate), digits = 4), " (", 
                                                           round(as.numeric(rlt[[i]]$effectSize$conf.int[1]), digits = 4), ", ", 
                                                           round(as.numeric(rlt[[i]]$effectSize$conf.int[2]), digits = 4), ")"),
                                                    round(as.numeric(rlt[[i]]$power), digits = 4))
          if(i == 1){
            # displayTable <- rlt[[1]]$simulation
            displayTable <- rlt[[1]]$vpc_treatment
            timeLimit <- rlt[[1]]$timeLimit
          }else{
            # displayTable <- rbind(displayTable, rlt[[i]]$quantile_treatment)
            displayTable <- rbind(displayTable, rlt[[i]]$vpc_treatment)
            timeLimit <- max(timeLimit, rlt[[i]]$timeLimit)
          }
        }
        meanTable <- as_tibble(meanTable)
        remove_modal_spinner()
        output[[paste0("summaryTitle")]] <- renderUI({tagList(h5("Summary of Simulated Sample Size Estimation"))})
        output$summaryPanel <- renderUI({
          tagList(
            # h5("Descriptive statistics"),
            # h5(paste0("Selected endpoint: ", switch(input$endpointCT,"AVL" = "Absolute Viral Load","AUC" = "Area under Viral Dynamics Curve"))),
            h6(paste0("Title: Statistics of log 10 ", switch(input$endpointCT,"AVL" = "absolute viral load","AUC" = "area under viral dynamics curve"),
                      " at Day ", controlFlow$treatmentRecord[[1]]$duration)),
            # h5(paste0("The simulated control group: ", round(rlt[[1]]$controlMean, digits = 4), "±", round(rlt[[1]]$controlSD, digits = 4))),
            # h5(paste0("The simulated treatment group: ", round(rlt[[1]]$treatmentMean, digits = 4), "±", round(rlt[[1]]$treatmentSD, digits = 4))),
            # h5(paste0("The effect size (Cohen's d): ", round(rlt[[1]]$effectSize$estimate, digits = 4), " (", round(rlt[[1]]$effectSize$conf.int[1], digits = 4), ", ", round(rlt[[1]]$effectSize$conf.int[2], digits = 4), ")")),
            rhandsontable(meanTable,readOnly = TRUE,width = "100%",rowHeaders = NULL)%>%
              hot_cols(colWidths = c(100, 100, 100, 100, 100)),
            # rhandsontable(powerTable,readOnly = TRUE,rowHeaderWidth = 100)%>%
            #   hot_cols(colWidths = c(200, 150, 150, 150, 150)),
            hr(),
            h6("Title: Result of sample size estimation"),
            h6(paste0("Based on the given ", input$powerCT, "% power and ", input$significanceCT, "% significance level")),
            h6(paste0("The sample size of control group is ",rlt[[1]]$controlN," and the treatment group is ",rlt[[1]]$treatmentN))
          )
        })
        displayTable$init <- as.factor(displayTable$init)
        output$summaryPlot <- renderPlot({viralCTVisualise(displayTable, timeLimit = timeLimit)})

        hide_spinner("myspinner") # Hide spinner
      }

      if(input$clinicalTrialSelect == 2){
        show_modal_progress_line(color = "#001158", text = "Start simulating")

        meanTable <- c()
        powerTable <- c()
        displayTable <- c()
        timeLimit <- c()
        treatmentList <- c(1:rv$keep_track)
        if(input$controlSelectionPower != "No Treatment"){
          treatmentList <- treatmentList[treatmentList != as.numeric(readr::parse_number(input$controlSelectionPower))]
        }
        print(treatmentList)
        for(i in treatmentList){
          rlt[[i]] <- suppressWarnings(
            empiricalPower(input, output, controlFlow, currentNo = i)
          )
          meanTable$Control <- c(round(as.numeric(rlt[[1]]$controlMean), digits = 4), round(as.numeric(rlt[[1]]$controlSD), digits = 4))
          meanTable[[paste0("Treatment", i)]] <- c(round(as.numeric(rlt[[i]]$treatmentMean), digits = 4), round(as.numeric(rlt[[i]]$treatmentSD), digits = 4))

          powerTable[[paste0("Treatment", i)]] <- c(paste0(round(rlt[[i]]$effectSize$estimate, digits = 4), " (", round(rlt[[i]]$effectSize$conf.int[1], digits = 4), ", ", round(rlt[[i]]$effectSize$conf.int[2], digits = 4), ")"),
                                                    round(rlt[[i]]$power, digits = 4))
          if(i == 1){
            # displayTable <- rlt[[1]]$simulation
            displayTable <- rlt[[1]]$vpc_treatment
            timeLimit <- rlt[[1]]$timeLimit
          }else{
            displayTable <- rbind(displayTable, rlt[[i]]$vpc_treatment)
            timeLimit <- max(timeLimit, rlt[[i]]$timeLimit)
          }
        }
        meanTable <- as_tibble(meanTable)
        meanTable <- cbind(data.frame(Measure = c("Mean", "SD"), meanTable))
        powerTable <- as_tibble(powerTable)
        powerTable <- cbind(data.frame(Parameter = c("Effect Size (Cohen's d)", "Empirical Power"), powerTable))
        # number <- as.numeric(str_extract(input$treatmentSelectionPower, "\\d+\\.?\\d*"))
        # rlt <- suppressWarnings(empiricalPower(input, output, controlFlow, currentNo = number))
        remove_modal_spinner()
        output[[paste0("summaryTitle")]] <- renderUI({tagList(h5("Summary of Simulated Power Analysis"))})
        output$summaryPanel <- renderUI({
          tagList(
            # h5("Descriptive statistics"),
            # h5(paste0("Selected Endpoint: ", switch(input$endpointPower,"AVL" = "Absolute Viral Load","AUC" = "Area under Viral Dynamics Curve"))),
            h6(paste0("Title: Statistics of log 10 ", switch(input$endpointCT,"AVL" = "absolute viral load","AUC" = "area under viral dynamics curve"),
                    " at Day ", controlFlow$treatmentRecord[[1]]$duration)),
            # h5(paste0("The simulated control group: ", round(rlt[[1]]$controlMean, digits = 4), "±", round(rlt[[1]]$controlSD, digits = 4))),
            # h5(paste0("The simulated treatment group: ", round(rlt[[1]]$treatmentMean, digits = 4), "±", round(rlt[[1]]$treatmentSD, digits = 4))),
            rhandsontable(meanTable,readOnly = TRUE,width = "100%",rowHeaders = NULL)%>%
              hot_cols(colWidths = c(100, 100, 100, 100, 100)),
            hr(),
            h6("Title: Result of power simulation"),
            # h5(paste0("The effect size (Cohen's d): ", round(rlt[[1]]$effectSize$estimate, digits = 4), " (", round(rlt[[1]]$effectSize$conf.int[1], digits = 4), ", ", round(rlt[[1]]$effectSize$conf.int[2], digits = 4), ")")),
            h6(paste0("Based on the given ", input$significanceCT, "% significance level")),
            # h5(paste0("The empirical power is ",rlt[[1]]$power))
            rhandsontable(powerTable,readOnly = TRUE,width = "100%",rowHeaders = NULL)%>%
              hot_cols(colWidths = c(200, 150, 150, 150, 150))
          )
        })
        
        displayTable$init <- as.factor(displayTable$init)
        output$summaryPlot <- renderPlot({viralCTVisualise(displayTable, timeLimit = timeLimit)})

        hide_spinner("myspinner") # Hide spinner
      }
    }else{
      # It is the same as the sample size estimation;
      # Accordion ID is not triggered when the user does not click on the accordion item.
      show_modal_progress_line(color = "#001158", text = "Searching sample size")
      
      meanTable <- c()
      powerTable <- c()
      displayTable <- c()
      timeLimit <- c()
      # number <- as.numeric(str_extract(input$treatmentSelectionCT, "\\d+\\.?\\d*"))
      treatmentList <- c(1:rv$keep_track)
      if(input$controlSelectionCT != "No Treatment"){
        treatmentList <- treatmentList[treatmentList != as.numeric(readr::parse_number(input$controlSelectionCT))]
      }
      for(i in treatmentList){
        rlt[[i]] <- suppressWarnings(
          simClinicalTrial(input, output, controlFlow, currentNo = i)
        )
        meanTable$Control <- c(round(as.numeric(rlt[[1]]$controlMean), digits = 4), round(as.numeric(rlt[[1]]$controlSD), digits = 4))
        meanTable[[paste0("Treatment", i)]] <- c(round(as.numeric(rlt[[i]]$treatmentMean), digits = 4), round(as.numeric(rlt[[i]]$treatmentSD, digits = 4)))
        
        # powerTable[[paste0("Treatment", i)]] <- c(paste0(round(as.numeric(rlt[[i]]$effectSize$estimate), digits = 4), " (", 
        #                                                  round(as.numeric(rlt[[i]]$effectSize$conf.int[1]), digits = 4), ", ", 
        #                                                  round(as.numeric(rlt[[i]]$effectSize$conf.int[2]), digits = 4), ")"),
        #                                           round(as.numeric(rlt[[i]]$power), digits = 4))
        est  <- as.numeric(rlt[[i]]$effectSize$estimate)
        ci1  <- as.numeric(rlt[[i]]$effectSize$conf.int[1])
        ci2  <- as.numeric(rlt[[i]]$effectSize$conf.int[2])
        pwr  <- as.numeric(rlt[[i]]$power)
        
        powerTable[[paste0("Treatment", i)]] <- c(
          paste0(
            round(est, 4), " (",
            round(ci1, 4), ", ",
            round(ci2, 4), ")"
          ),
          round(pwr, 4)
        )
        if(i == 1){
          # displayTable <- rlt[[1]]$simulation
          displayTable <- rlt[[1]]$vpc_treatment
          timeLimit <- rlt[[1]]$timeLimit
        }else{
          # displayTable <- rbind(displayTable, rlt[[i]]$quantile_treatment)
          displayTable <- rbind(displayTable, rlt[[i]]$vpc_treatment)
          timeLimit <- max(timeLimit, rlt[[i]]$timeLimit)
        }
      }
      meanTable <- as_tibble(meanTable)
      remove_modal_spinner()
      output[[paste0("summaryTitle")]] <- renderUI({tagList(h5("Summary of Simulated Sample Size Estimation"))})
      output$summaryPanel <- renderUI({
        tagList(
          # h5("Descriptive statistics"),
          # h5(paste0("Selected endpoint: ", switch(input$endpointCT,"AVL" = "Absolute Viral Load","AUC" = "Area under Viral Dynamics Curve"))),
          h6(paste0("Title: Statistics of log 10 ", switch(input$endpointCT,"AVL" = "absolute viral load","AUC" = "area under viral dynamics curve"),
                    " at Day ", controlFlow$treatmentRecord[[1]]$duration)),
          # h5(paste0("The simulated control group: ", round(rlt[[1]]$controlMean, digits = 4), "±", round(rlt[[1]]$controlSD, digits = 4))),
          # h5(paste0("The simulated treatment group: ", round(rlt[[1]]$treatmentMean, digits = 4), "±", round(rlt[[1]]$treatmentSD, digits = 4))),
          # h5(paste0("The effect size (Cohen's d): ", round(rlt[[1]]$effectSize$estimate, digits = 4), " (", round(rlt[[1]]$effectSize$conf.int[1], digits = 4), ", ", round(rlt[[1]]$effectSize$conf.int[2], digits = 4), ")")),
          rhandsontable(meanTable,readOnly = TRUE,width = "100%",rowHeaders = NULL)%>%
            hot_cols(colWidths = c(100, 100, 100, 100, 100)),
          # rhandsontable(powerTable,readOnly = TRUE,rowHeaderWidth = 100)%>%
          #   hot_cols(colWidths = c(200, 150, 150, 150, 150)),
          hr(),
          h6("Title: Result of sample size estimation"),
          h6(paste0("Based on the given ", input$powerCT, "% power and ", input$significanceCT, "% significance level")),
          h6(paste0("The sample size of control group is ",rlt[[1]]$controlN," and the treatment group is ",rlt[[1]]$treatmentN))
        )
      })
      displayTable$init <- as.factor(displayTable$init)
      output$summaryPlot <- renderPlot({viralCTVisualise(displayTable, timeLimit = timeLimit)})
      
      hide_spinner("myspinner") # Hide spinner
    }


  })

  # The dose body weight control for the dynamic loading dose in PKPD Simulation
  observeEvent(eventExpr = {
    buttons <- paste0("doseControl_",1:rv$keep_track)
    list_of_buttons = NULL
    for(var in buttons) {
      list_of_buttons <- append(list_of_buttons, input[[var]])
    }
    list_of_buttons
  }, {

    selectTab <- as.numeric(readr::parse_number(input$dosePanel))
    drugTab <- as.numeric(readr::parse_number(input[[paste0("drugControl_",selectTab)]])) #select dosing regimen's drug input

    if(!input[[paste0("doseControl_", selectTab)]]){
      # updateNumericInput(session, paste0("init1_1_",selectTab), label = "Loading Dose (mg):", value = 5*input$bw)
      output[[paste0("ld_", selectTab)]] <- renderUI({
        numericInput((paste0("init1_1_", selectTab)), HTML("Loading Dose (mg): <br/><br/>"), value = controlFlow$currentDR[[drugTab]]$initial_dose*input$bw, min = 0, max = 30, step = 1)
      })
      # numericInput("init1_1_1", "Loading Dose (mg/kg):", value = controlFlow$currentDR$initial_dose, min = 0, max = 30, step = 1)
      updateNumericInput(session, paste0("amt1_1_",selectTab), label = "Maintenance Dose (mg):", value = controlFlow$currentDR[[drugTab]]$maintain_dose*input$bw)
    }else{
      output[[paste0("ld_", selectTab)]] <- renderUI({
        numericInput((paste0("init1_1_", selectTab)), HTML("Loading Dose (mg/kg): <br/><br/>"), value = controlFlow$currentDR[[drugTab]]$initial_dose, min = 0, max = 30, step = 1)
      })
      updateNumericInput(session, paste0("amt1_1_",selectTab), label = "Maintenance Dose (mg/kg):", value = controlFlow$currentDR[[drugTab]]$maintain_dose)
    }


  })
  # Drug Control for the dynamic loading dose in PKPD Simulation
  observeEvent(eventExpr = {
    buttons <- paste0("drugControl_",1:rv$keep_track)
    list_of_buttons = NULL
    for(var in buttons) {
      list_of_buttons <- append(list_of_buttons, input[[var]])
    }
    list_of_buttons
  }, {

    selectTab <- as.numeric(readr::parse_number(input$dosePanel))
    drugTab <- as.numeric(readr::parse_number(input[[paste0("drugControl_",selectTab)]])) #select dosing regimen's drug input
    
    if(nrow(controlFlow$dosingRegimen)>0){
      tempDR <- controlFlow$dosingRegimen[controlFlow$dosingRegimen$Name == input[[paste0("drugNameInput",drugTab)]],]
      if(isTruthy(tempDR)){
        if(nrow(tempDR)>0){
          #update the dosing regimen from the dataset
          controlFlow$currentDR[[selectTab]] <- data.frame(initial_dose = floor(max(tempDR$load.dose%>% as.numeric)/70.0),
                                                           maintain_dose = floor(max(tempDR$main.dose%>% as.numeric)/70.0),
                                                           dosing_interval = max(tempDR$dose.int),
                                                           duration = max(tempDR$duration))
          
          
        }else{
          controlFlow$currentDR[[selectTab]] <- controlFlow$refDR
          if(!is.null(input[[paste0("drugNameInput",drugTab)]])){
            if(input$virusFamilyInput!="" && input$virusInput != "" && input[[paste0("drugNameInput",drugTab)]] != ""){
              showNotification(paste("Warning: Recommended dosing regimen for ",  input[[paste0("drugNameInput",drugTab)]]," cannot be found. The default value has been filled."), duration = 5, type = "warning", session = session)
            }
          }
        }
        
      }

    }
    
    #update the dosing regimen
    if(!input[[paste0("doseControl_", selectTab)]]){
      # updateNumericInput(session, paste0("init1_1_",selectTab), label = "Loading Dose (mg):", value = 5*input$bw)
      output[[paste0("ld_", selectTab)]] <- renderUI({
        numericInput((paste0("init1_1_", selectTab)), HTML("Loading Dose (mg): <br/><br/>"), value = controlFlow$currentDR[[selectTab]]$initial_dose*input$bw, min = 0, max = 30, step = 1)
      })
      # numericInput("init1_1_1", "Loading Dose (mg/kg):", value = controlFlow$currentDR$initial_dose, min = 0, max = 30, step = 1)
      updateNumericInput(session, paste0("amt1_1_",selectTab), label = "Maintenance Dose (mg):", value = controlFlow$currentDR[[selectTab]]$maintain_dose*input$bw)
    }else{
      output[[paste0("ld_", selectTab)]] <- renderUI({
        numericInput((paste0("init1_1_", selectTab)), HTML("Loading Dose (mg/kg): <br/><br/>"), value = controlFlow$currentDR[[selectTab]]$initial_dose, min = 0, max = 30, step = 1)
      })
      updateNumericInput(session, paste0("amt1_1_",selectTab), label = "Maintenance Dose (mg/kg):", value = controlFlow$currentDR[[selectTab]]$maintain_dose)
    }
    # updateNumericInput(inputId = paste0("init1_1_", selectTab), session = session,value = controlFlow$currentDR[[selectTab]]$initial_dose)
    updateNumericInput(inputId = paste0("D1_", selectTab), session = session,value = controlFlow$currentDR[[selectTab]]$duration)
    # updateNumericInput(inputId = paste0("amt1_1_", selectTab), session = session,value = controlFlow$currentDR[[selectTab]]$maintain_dose)
    updateNumericInput(inputId = paste0("ii1_", selectTab), session = session,value = controlFlow$currentDR[[selectTab]]$dosing_interval)
    
  }, ignoreInit = TRUE)



  observeEvent(input$logControl,{

    if(length(resultRecord$result) <= 3){
      return()
    }else{
      lapply(1:(rv$keep_track), function(tabNo){
        testDF <- resultRecord$result[[tabNo]]
        output[[paste0("PK", tabNo)]] <- renderPlot({pkVisualise(testDF, input$logControl, controlFlow$ecSelect)})

      })
    }

  }, ignoreInit = TRUE)
  
  session$onSessionEnded(function() {
    dbDisconnect(pppDB)
    stopApp()
  })
}