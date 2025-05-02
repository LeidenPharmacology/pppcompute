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
viralDynamicsVisualise <- function(virusExtra, Threshold = 1e4, Unit = "PFU/mL", timeLimit){
  vp <- c()
  vp <- ggplot(data=virusExtra$virus_qt,aes(x=Time))+
    geom_line(aes(y=qt_50), color = "#11772D",linetype=1, linewidth=1)+
    geom_ribbon(aes(ymin=qt_025, ymax=qt_975), fill = "#11772D", alpha = 0.2)+
    xlab("Time (Hour)")+
    xlim(0, timeLimit*24)+
    theme_bw()+
    scale_y_log10()+
    theme(legend.position = "none")+
    theme(axis.title.x = element_text(face = 'bold', size = 15),
          axis.title.y = element_text(face = 'bold', size = 15),
          axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
          strip.text.x = element_text(face = 'bold', size = 10))
  
  vp <- vp+geom_text(aes(x=timeLimit*24, y=unique(Threshold), label = "Reference"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
    annotate("segment", x=0, xend=timeLimit*24, y=Threshold, yend=Threshold, linetype="dashed", linewidth=1)
  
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
            axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 10))
  }else{
    pk <- ggplot(data=testDF$tissue_qt,aes(x=Time/24))+
      geom_line(aes(y=qt_50, color = Tissue),linetype=1, linewidth=1)+
      geom_ribbon(aes(ymin=qt_025, ymax=qt_975, fill = Tissue), alpha = 0.2)+
      xlab("Time (day)")+
      theme_bw()+
      theme(legend.position="bottom")+
      theme(axis.title.x = element_text(face = 'bold', size = 15),
            axis.title.y = element_text(face = 'bold', size = 15),
            axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 10))
  }
  
  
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
  tempRegimen[['Regimen']] <- tabNo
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
      theme(legend.text=element_text(size=11))+
      guides(color = guide_legend(title = "Efficacy threshold"))+
      xlim(0, max(tempDF$Concentration))+
      theme(axis.title.x=element_blank(),
            axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.title.y = element_text(face = 'bold', size = 15),
            axis.text.y = element_text(face = 'bold', size = 10, color = 'black')
      )
  }else{
    p1 <- p1+geom_line(aes(y=PTA, group = Tissue, color = Tissue), linetype=1, linewidth=1)+
      geom_point(aes(y=PTA,group = Tissue, color = Tissue), size=2)+
      xlab("")+
      ylab("PTA (%)")+
      ylim(0,100)+
      theme_bw()+
      theme(
        legend.position = "None"
      )+
      theme(legend.text=element_text(size=11))+
      guides(color = guide_legend(title = "Efficacy threshold"))+
      xlim(0, max(tempDF$Concentration))+
      theme(axis.title.x=element_blank(),
            axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.title.y = element_text(face = 'bold', size = 15),
            axis.text.y = element_text(face = 'bold', size = 10, color = 'black')
      )
  }
  
  widthTemp <- max(tempDF$Concentration)/20
  tempHist <- controlFlow$ecHist
  if(controlFlow$ecSelect == "EC50"){
    tempHist <- controlFlow$ec50Hist
  }
  p2 <- ggplot()+
    geom_histogram(data = tempHist,binwidth= widthTemp,position = "identity",
                   aes(value,y = after_stat(count)),alpha = 0.2)+
    theme_bw()+
    xlim(0, max(tempDF$Concentration))+
    theme(legend.position = "none")+
    theme(axis.title.x = element_text(face = 'bold', size = 15),
          axis.title.y = element_text(face = 'bold', size = 15),
          axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
          strip.text.x = element_text(face = 'bold', size = 10),
    )+
    xlab(paste0(controlFlow$ecSelect, " (mg/L)"))
  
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
  controlFlow <- reactiveValues()
  controlFlow$queryTable <- reactiveValues()
  controlFlow$pkTable <- reactiveValues()# this is new for getting pk value
  controlFlow$drugTable <- reactiveValues()
  controlFlow$pkOtherTable <- reactiveValues()# this is new for getting pk value
  controlFlow$pkTissueTable <- reactiveValues()#this is new for getting tissue partition
  controlFlow$popModel <- reactiveValues()#this is new for getting model library records
  controlFlow$icTable <- reactiveValues()# this is new for getting ic50/ec50 values
  controlFlow$displayTable <- reactiveValues()
  controlFlow$vdss <- reactiveValues()
  controlFlow$cl <- reactiveValues()
  controlFlow$fbio <- reactiveValues()
  controlFlow$proteinBinding <- reactiveValues()
  controlFlow$ecRecord <- reactiveValues()
  controlFlow$ecHist <- reactiveValues() # this is parameter containing EC90 values
  controlFlow$ec50Hist <- reactiveValues()
  controlFlow$virusList <- reactiveValues()
  controlFlow$omega <- c(0.2^2, 0.2^2) #c("est.vd", "est.cl")
  controlFlow$simulate <- reactiveValues()
  controlFlow$ecSelect <- reactiveValues()
  controlFlow$dosingRegimen <- reactiveValues()
  controlFlow$currentDR <- reactiveValues()
  controlFlow$refDR <- reactiveValues()
  resultRecord <- reactiveValues()
  resultRecord$result <- reactiveValues()
  message.id <- NULL
  rv <- reactiveValues(keep_track = c(1)) # create one for checking the tab panel number
  rv$current_tab <- 1
  
  #locally load the connection of the database
  # pppDB <- dbConnect(RSQLite::SQLite(), paste0(dirname(getwd()),"/R/Data/PPP_db.sqlite"))
  pppDB <- dbConnect(RSQLite::SQLite(), paste0("Data/PPP_db.sqlite"))
  observe({
    controlFlow$virusList <- dbReadTable(pppDB, "Virus_Info")
    
    #virus name
    virusName <- paste(controlFlow$virusList$Virus.Name,"(",controlFlow$virusList$Virus,")")
    virusFamily <- controlFlow$virusList$Virus.Family %>% unique
    virusGroup <- controlFlow$virusList$Virus.Group %>% unique
    updateSelectizeInput(session, inputId = "virusInput", choices = sort(virusName))
    updateSelectizeInput(session, inputId = "virusFamilyInput", choices = c("Select Viral Family"="", sort(virusFamily)))
    updateSelectizeInput(session, inputId = "virusGroupInput", choices = c("Select Viral Group"="", sort(virusGroup)))
    
    #initialise the dosing regimen
    tempDF <- data.frame(initial_dose = 5, maintain_dose = 5, dosing_interval = 24, duration = 6)
    controlFlow$currentDR <- tempDF
    controlFlow$refDR <- tempDF
    
  })
  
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
      # print(pkOtherParameter)
      
      updateNumericInput(session = session, inputId = "vdss", value = controlFlow$vdss)
      updateNumericInput(session = session, inputId = "cl", value = controlFlow$cl)
      updateNumericInput(session = session, inputId = "FBio", value = controlFlow$fbio)
      updateNumericInput(session = session, inputId = "proteinBinding", value = controlFlow$proteinBinding)
      #update the pk/pd parameters
      choiceList <- c(50000)
      ecParameter <- ecParameter[((ecParameter$standard_type=='EC50'|ecParameter$standard_type=='IC50') & ecParameter$Name==input$drugNameInput),]
      ecParameter <- na.omit(ecParameter)

      if(nrow(ecParameter)!=0){
        choiceList <- median(ecParameter$standard_value)
        ecParameter$value <- as.numeric(ecParameter$standard_value)*drugTable$full_MW[1]/1e3/1e3 # now is output EC50
        # as.numeric(ecParameter$standard_value (nM))*1e-9 (Mol)
        # drugTable$full_MW[1] (g/Mol) *1e3 (mg/Mol)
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
        tempDR <- controlFlow$dosingRegimen[controlFlow$dosingRegimen$drug_name == input$drugNameInput,]
        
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
          # controlFlow$currentDR <- data.frame(initial_dose = median(tempDR$initial_dose %>% as.numeric), 
          #                                     maintain_dose = median(tempDR$maintain_dose %>% as.numeric), 
          #                                     dosing_interval = 24, 
          #                                     duration = str_split_fixed(tempDR$duration, "[\\.,\\|]", 2)[,1] %>% na.omit %>% as.numeric %>% median)
          controlFlow$currentDR <- data.frame(initial_dose = tempDR$initial_dose[1] %>% as.numeric, 
                                              maintain_dose = floor(tempDR$maintain_dose[1] %>% as.numeric), 
                                              dosing_interval = 24, 
                                              duration = floor(str_split_fixed(tempDR$duration, "[\\.,\\|]", 2)[1,1] %>% as.numeric))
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
      
    }
    
  },ignoreInit = TRUE)
  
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
    
  })
  
  observeEvent(any(c(input$virusInput!="", input$virusFamilyInput!="")), {
    virus <- sub("\\ \\(.*", "", input$virusInput)
    virusTarget <- ""
    if(virus=="" || !is.na(virus)){
      virusTarget <- controlFlow$virusList[(controlFlow$virusList$Virus.Family==input$virusFamilyInput),]$Virus.Name
      virus <- controlFlow$virusList[(controlFlow$virusList$Virus.Family==input$virusFamilyInput),]$Virus
    }else{
      virusTarget <- controlFlow$virusList[(controlFlow$virusList$Virus.Name==virus),]
      virusTarget <- virusTarget[1,]$Virus
    }
    
    if(is.null(nrow(controlFlow$queryTable))){
      controlFlow$queryTable <- dbReadTable(pppDB, "Approved_Drug")
      controlFlow$queryTable <- controlFlow$queryTable[,-c(6,7)]
    }
    
    controlFlow$displayTable <- controlFlow$queryTable[(grepl(paste(c(virus, virusTarget),collapse="|"), controlFlow$queryTable$virus_names)),]
    controlFlow$displayTable <- controlFlow$displayTable[,-c(3:5)]
    updateSelectizeInput(inputId = 'drugNameInput', session = session,choices = sort(unique(controlFlow$displayTable$Name)))
    
    # output$drugCandidateTable <- renderDT({
    #   
    #   return(controlFlow$displayTable)
    # },options = list(
    #   autoWidth = TRUE,
    #   columnDefs = list(list(width = '200px', targets = "_all"))
    # ))
    #after getting the drug list
    controlFlow$pkTable <- dbReadTable(pppDB, "Drug_PK_Property")
    controlFlow$pkTable <- controlFlow$pkTable[controlFlow$pkTable$chembl_id %in% controlFlow$displayTable$chembl_id,]
    controlFlow$pkOtherTable <- dbReadTable(pppDB, "Drug_PK_Other")
    controlFlow$pkTissueTable <- dbReadTable(pppDB, "Drug_Tissue_Partition")
    controlFlow$icTable <- dbReadTable(pppDB, "Bioassay_Virus_Drug")
    controlFlow$popModel <- dbReadTable(pppDB, "Drug_Model_Library")
    controlFlow$dosingRegimen <- dbReadTable(pppDB, "Dosing_Regimen")
    #filter drugs
    controlFlow$icTable <- controlFlow$icTable[controlFlow$icTable$chembl_id %in% controlFlow$displayTable$chembl_id,]
    #filter virus or virus family
    controlFlow$icTable <- controlFlow$icTable[(grepl(paste(c(virus, virusTarget),collapse="|"), controlFlow$icTable$Virus)),]
    controlFlow$icTable <- controlFlow$icTable[,-c(3:7,11:25)]
    controlFlow$icTable <- unique(controlFlow$icTable)

    controlFlow$dosingRegimen <- controlFlow$dosingRegimen[(grepl(paste(c(virus, virusTarget),collapse="|"), controlFlow$dosingRegimen$virus)),]
    if(nrow(controlFlow$dosingRegimen) <= 0){
      controlFlow$currentDR <- controlFlow$refDR
    }
  })
  
  observeEvent(input$addDosingRegimen, {
    
    tabNo <- rv$keep_track+1
    if(tabNo>5){
      showNotification("Error: The maximum number of dosing regimen plan is 5.", duration = 15, type = "error", session = session)
      return()
    }
    
    insertTab(inputId = "dosePanel", 
              tab = tabPanel(paste("Regimen", tabNo),
                             fluidRow(
                               column(12,
                                      prettySwitch(paste0("doseControl_", tabNo),label = "Dosing per Body Weight",value = TRUE,status = "primary",fill = TRUE)
                               )
                             ),
                             fluidRow(
                               column(6,
                                      uiOutput((paste0("ld_", tabNo))),
                                      # numericInput((paste0("init1_1_", tabNo)), "Loading Dose (mg/kg):", value = controlFlow$currentDR$initial_dose, min = 0, max = 30, step = 1),
                                      numericInput((paste0("D1_", tabNo)),"Duration (day):",min = 1, max = 6, value = controlFlow$currentDR$duration,step = 1)
                               )
                               ,column(6,
                                      numericInput((paste0("amt1_1_", tabNo)),"Maintenance Dose (mg/kg):", min = 0, max = 30, value = controlFlow$currentDR$maintain_dose, step = 1),
                                      numericInput((paste0("ii1_", tabNo)),"Dosing Interval (h):",min = 1, max = 24,value=controlFlow$currentDR$dosing_interval, step=1)
                               )
                             )
              ),
              target = paste("Regimen", tabNo-1), 
              position = "after", 
              select = TRUE,
              session = session)
    
    rv$keep_track <- rv$keep_track+1
  })
  
  observeEvent(input$removeDosingRegimen, {
    
    tabNo <- rv$keep_track
    if(tabNo == 1){
      showNotification("Error: The minimum number of dosing regimen plan is 1.", duration = 15, type = "error", session = session)
      return()
    }
    
    removeTab(inputId = "dosePanel",target = paste("Regimen", tabNo), session = session)
    
    rv$keep_track <- rv$keep_track-1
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
                              choices = c("EC50", "EC90"),selected = "EC90", width = "50%"),
               
             )
      )
    )
  })
  output$pdTargetPanelMechanistic <- renderUI({
    tagList(
      column(12,
             fluidRow(
               numericInput("viralLoad", label = "Initial Virus Number",value = 1e8,min = 1e4,max = 1e12, step = 1e1),
               # strong(h6(HTML(paste("<br/><br/><br/> ≥")))),
               numericInput("cellNumber", label = "Initial Cell Number",value = 1e8,min = 1e4,max = 1e12, step = 1e1)
             ),
             fluidRow(
               numericInput("thresholdVirus", label = "Reference Viral Load", value = 1e5)
             )
      )
    )
  })
  output$modelSelectPanel <- renderUI({
    presentList <- controlFlow$popModel[controlFlow$popModel$drug ==input$drugNameInput, ]
    if(nrow(presentList)==0){
      return(NULL)
    }
    
    tagList(
      fluidRow(
        column(12,
               selectizeInput(inputId = 'modelSelection',
                              width = "100%",
                              multiple = FALSE,
                              label = 'Model Library',
                              choices = c("Select" = "", presentList$file_name)
               )
        )
      )
      
    )
  })
  output$summaryDisplay <- renderUI({
    tagList(
      h5("Welcome to PPP-COMPUTE demo.\n Please leave your comments.")
    )
  })
  output$pkModelDetail <- renderUI({
    presentList <- controlFlow$popModel[controlFlow$popModel$drug ==input$drugNameInput, ]
    if(nrow(presentList)==0){
      return(NULL)
    }
    
    tagList(
      fluidRow(
        column(width = 12, 
               actionButton(inputId = "showModelDetail", label = "Model Details", icon = tags$i(class = "fa-solid fa-plus"),
                            style="color: #fff; background-color: #001158; border-color: #001158"
                            , class = 'rightAlign')
        )
      )
    )
  })
  observeEvent(input$administrationRouteSelection, {
    if(input$administrationRouteSelection == "Oral"){
      output$oralPKParameter <- renderUI({
        tagList(
          fluidRow(
            column(6,
                   numericInput("FBio", HTML(paste("Bioavailability (%): <br/><br/>")), controlFlow$fbio, min = 0, max = 100)
            ),
            column(6,
                   numericInput("ka", "Absorption Rate constant (/h):", NA, min = 0, max = 1)
            )
          )
        )
      })
    }else{
      output$oralPKParameter <- renderUI({NULL})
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
    if(!(any(is.numeric(c(input$vdss,input$cl))))||any(is.na(c(input$vdss,input$cl)))){
      
      showNotification("Error: Volume of Distribution or Clearance is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Volume of Distribution or Clearance need to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    if(nrow(controlFlow$ec50Hist) == 0){
      showNotification("Error: EC50 of the selected drug is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("The EC50 needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    if(input$modelSwitch == TRUE && input$modelSelection == ""){
      showNotification("Error: PK/PD model is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("A model needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    if(!isTruthy(input$targetEC)){
      showNotification("Error: PD parameters are missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Pharmacodynamical parameters needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    # set up the output tabSetPanel: displayMain
    # and generate the simulation results
    controlFlow$ecSelect <- input$targetEC
    if((rv$keep_track) > 1){
      #remove all tabs before
      if(rv$current_tab>1){
        for (tabNo in 2:rv$current_tab){
          removeTab(inputId = "displayMain",target = paste("Regimen", tabNo), session = session)
        }
      }
      tempLocal <- c()
      for (tabNo in 2:(rv$keep_track)){
        insertTab(inputId = "displayMain", 
                  tab = tabPanel(title = paste("Regimen", tabNo),
                                 br(),
                                 fluidRow(
                                   box(width = 12,collapsible = FALSE,title = "Pharmacokinetics",
                                       status = "navy",
                                       solidHeader = TRUE,
                                       fluidRow(
                                         column(8,
                                                shinycssloaders::withSpinner(
                                                  
                                                  plotOutput(paste0("PK", tabNo),height="300px")
                                                )
                                         ),
                                         column(4,
                                                # bs4ValueBox(
                                                  uiOutput(paste0("rltTableTitle", tabNo)),
                                                  rHandsontableOutput(paste0("rltSummary", tabNo), height = "100px"),
                                                  uiOutput(paste0("pkSummaryTitle", tabNo)),
                                                  rHandsontableOutput(paste0("pkSummaryTable", tabNo), height = "150px")
                                                # )
                                                
                                         )
                                       )
                                   ),# end of Box 1
                                   box(width = 12,collapsible = FALSE,title = uiOutput(paste0("secondTitle", tabNo)),
                                       status = "olive",
                                       solidHeader = TRUE,
                                       fluidRow(
                                         column(8,
                                                uiOutput(paste0("PTAPlotTitle", tabNo)),
                                                shinycssloaders::withSpinner(
                                                  plotOutput(paste0("PTASteady", tabNo),height="350px")
                                                )
                                         ),
                                         column(4,
                                                uiOutput(paste0("minMaxPTATableTitle", tabNo)),
                                                shinycssloaders::withSpinner(
                                                  rHandsontableOutput(paste0("minMaxPTATable", tabNo))
                                                )
                                         )
                                       )
                                   )# end of Box 2
                                 )
                  ),
                  target = paste("Regimen", tabNo-1), 
                  position = "after", 
                  select = FALSE,
                  session = session)
        
      }# end of the for loop for rv tab
      rv$current_tab <- rv$keep_track
      resultRecord$result <- lapply(1:(rv$keep_track), function(tabNo){
        testDF <- c()
        tempLocal <- c()
        testDF <- pkpdSimulationDynamic(input,output,controlFlow, tabNo)
        virusExtra <- c()
        if(input$pdSelect == "Mechanistic model"){
          virusExtra <- pkpdSimulationViral(input,output,controlFlow, tabNo)
        }
        
        output[[paste0("rltTableTitle", tabNo)]] <- renderUI({tagList(h6(paste("Table: Dosing regimen summary")))})
        output[[paste0("rltSummary", tabNo)]] <- renderRHandsontable({
          rhandsontable(dosingRegimenTable(input, tabNo), width = 500, readOnly = TRUE, rowHeaders = NULL) %>%
            hot_cols(colWidths = c(80, 100, 100, 100, 100))
        })
        output[[paste0("pkSummaryTitle", tabNo)]] <- renderUI({tagList(h6(paste("Table: Pharmacokinetic simulation summary")))})
        output[[paste0("pkSummaryTable", tabNo)]] <- renderRHandsontable({
          rhandsontable(testDF$c_table, width = 500, readOnly = TRUE, rowHeaders = NULL) %>%
            hot_cols(colWidths = c(80, 100, 100, 100, 100))
        })
        output[[paste0("PK", tabNo)]] <- renderPlot({pkVisualise(testDF, input$logControl, input$targetEC)})
        if(input$pdSelect == "PTA"){
          output[[paste0("secondTitle", tabNo)]] <- renderUI({tagList(h5("Probability of Target Attainment"))})
          output[[paste0("PTAPlotTitle", tabNo)]] <- renderUI({tagList(h6("Figure: PTA based on the free drug plasma concentration"))})
          output[[paste0("PTASteady", tabNo)]] <- renderPlot({ptaVisualise(testDF, controlFlow)})
          output[[paste0("minMaxPTATableTitle", tabNo)]] <- renderUI({
            tagList(
              h6(paste("Table: Minimum/Maximum PTA corresponding to observed",input$targetEC,"values"))
            )
          })
          output[[paste0("minMaxPTATable", tabNo)]] <- renderRHandsontable({
            rhandsontable(ptaTable(testDF, controlFlow), width = 600, rowHeaders = NULL, readOnly = TRUE) %>%
              # hot_cols(c(1), halign='htLeft') %>%
              # hot_cols(c(2:6), halign='htRight') %>%
              hot_cols(colWidths = c(80,80,80,80,80, 120))
          })
        }
        if(input$pdSelect == "Mechanistic model"){
          output[[paste0("secondTitle", tabNo)]] <- renderUI({tagList(h5("Viral Dynamics"))})
          output[[paste0("PTAPlotTitle", tabNo)]] <- renderUI({tagList(h6("Figure: Viral load based on the free drug plasma concentration"))})
          output[[paste0("PTASteady", tabNo)]] <- renderPlot({viralDynamicsVisualise(virusExtra, Threshold = input$thresholdVirus, timeLimit = input[[paste0('D1_', tabNo)]])})
          output[[paste0("minMaxPTATableTitle", tabNo)]] <- renderUI({tagList(h6(paste("Table: Viral load decline corresponding to the reference value", input$thresholdVirus,"")))})
          output[[paste0("minMaxPTATable", tabNo)]] <- renderRHandsontable({
            rhandsontable(virusExtra$viralTable, width = 450, rowHeaders = NULL,readOnly = TRUE) %>%
              hot_cols(c(1:4), valign='htRight') %>%
              hot_cols(colWidths = c(90, 90, 100, 100))
          })
        }
        testDF$virusExtra <- virusExtra
        return(testDF)
      })
      
    }else{
      
      if(rv$current_tab>1){
        for (tabNo in 2:rv$current_tab){
          removeTab(inputId = "displayMain",target = paste("Regimen", tabNo), session = session)
        }
      }
      testDF <- c()
      tempLocal <- c()
      tabNo <- 1
      testDF <- pkpdSimulationDynamic(input,output,controlFlow, tabNo)
      virusExtra <- c()
      if(input$pdSelect == "Mechanistic model"){
        virusExtra <- pkpdSimulationViral(input,output,controlFlow, tabNo)
      }
      
      tempLocal[[tabNo]] <- testDF
      tempLocal[[tabNo]]$virusExtra <- virusExtra
      resultRecord$result <- tempLocal
      
      output[[paste0("rltTableTitle", tabNo)]] <- renderUI({tagList(h6(paste("Table: Dosing regimen summary")))})
      output[[paste0("rltSummary", tabNo)]] <- renderRHandsontable({
        rhandsontable(dosingRegimenTable(input, tabNo), width = 500, readOnly = TRUE, rowHeaders = NULL) %>%
          hot_cols(colWidths = c(80, 100, 100, 100, 100))
      })
      output[[paste0("pkSummaryTitle", tabNo)]] <- renderUI({tagList(h6(paste("Table: Pharmacokinetic simulation summary")))})
      output[[paste0("pkSummaryTable", tabNo)]] <- renderRHandsontable({
        rhandsontable(testDF$c_table, width = 500, readOnly = TRUE, rowHeaders = NULL) %>%
          hot_cols(colWidths = c(80, 100, 100, 100, 100))
      })
      output[[paste0("PK", tabNo)]] <- renderPlot({pkVisualise(testDF, input$logControl, input$targetEC)})
      if(input$pdSelect == "PTA"){
        output[[paste0("secondTitle", tabNo)]] <- renderUI({tagList(h5("Probability of Target Attainment"))})
        output[[paste0("PTAPlotTitle", tabNo)]] <- renderUI({tagList(h6("Figure: PTA based on the free drug plasma concentration"))})
        output[[paste0("PTASteady", tabNo)]] <- renderPlot({ptaVisualise(testDF, controlFlow)})
        output[[paste0("minMaxPTATableTitle", tabNo)]] <- renderUI({tagList(h6(paste("Table: Minimum/Maximum PTA corresponding to observed",input$targetEC,"values")))})
        output[[paste0("minMaxPTATable", tabNo)]] <- renderRHandsontable({
          disDF <- ptaTable(testDF, controlFlow)
          rhandsontable(disDF, width = 600, rowHeaders = NULL, readOnly = TRUE) %>%
            # hot_col("Site", halign='htLeft') %>%
            # hot_cols(c(2:6), valign='htRight') %>%
            hot_cols(colWidths = c(80,80,80,80,80, 120))
        })
      }
      if(input$pdSelect == "Mechanistic model"){
        output[[paste0("secondTitle", tabNo)]] <- renderUI({tagList(h5("Viral Dynamics"))})
        output[[paste0("PTAPlotTitle", tabNo)]] <- renderUI({tagList(h6("Figure: Viral load based on the free drug plasma concentration"))})
        output[[paste0("PTASteady", tabNo)]] <- renderPlot({viralDynamicsVisualise(virusExtra, Threshold = input$thresholdVirus, timeLimit = input[[paste0('D1_', tabNo)]])})
        output[[paste0("minMaxPTATableTitle", tabNo)]] <- renderUI({tagList(h6(paste("Table: Viral load decline corresponding to the reference value", input$thresholdVirus,"")))})
        output[[paste0("minMaxPTATable", tabNo)]] <- renderRHandsontable({
          rhandsontable(virusExtra$viralTable, width = 450, rowHeaders = NULL,readOnly = TRUE) %>%
            hot_cols(c(1:4), valign='htRight') %>%
            hot_cols(colWidths = c(90, 90, 100, 100))
        })
      }
    }

    #plot on the summary page
    output$summaryDisplay <- renderUI({NULL})
    summaryDF <- c()
    summaryDoseDF <- c()
    summaryPKDF <- c()
    
    for(i in 1:length(resultRecord$result)){
      tempDose <- dosingRegimenTable(input, i)
      
      summaryDoseDF <- rbind(summaryDoseDF, tempDose)
      if(input$pdSelect == "PTA"){
        tempDF <- resultRecord$result[[(i)]]$ptaMinMax
        tempDF$plan <- rep(paste("Regimen", i), nrow(resultRecord$result[[(i)]]$ptaMinMax))
        tempDF$fill <- c("Max PTA", "Min PTA")
        tempDF <- as_tibble(tempDF)
        summaryDF <- rbind(summaryDF, tempDF)
        summaryPKDF <- rbind(summaryPKDF, cbind(data.frame(Regimen = i), resultRecord$result[[(i)]]$c_table))
      }
      if(input$pdSelect == "Mechanistic model"){
        summaryDF <- rbind(summaryDF, resultRecord$result[[(i)]]$virus_qt)
        summaryPKDF <- rbind(summaryPKDF, cbind(data.frame(Regimen = i), resultRecord$result[[(i)]]$virusExtra$viralTable))
      }
      
    }
    summaryDF <- as_tibble(summaryDF)
    summaryDoseDF <- as_tibble(summaryDoseDF)
    
    if(input$pdSelect == "PTA"){
      output$summaryPlot <- renderPlot({
        ggplot(summaryDF, aes(x = plan, y = PTA, fill = fill)) +
          geom_col(width = 0.8, position = position_dodge(0.9)) +
          labs(x = "Dosing Regimen",
               y = "PTA (%)") +
          ylim(0,100)+
          theme_bw() +
          scale_fill_brewer(palette = "Set2")+
          labs(fill = paste(input$targetEC, "(mg/L)")) +
          theme(axis.title.x = element_text(face = 'bold', size = 15),
                axis.title.y = element_text(face = 'bold', size = 15),
                axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
                axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
                strip.text.x = element_text(face = 'bold', size = 10),legend.position="bottom")
      })
    }
    # if(input$pdSelect == "Mechanistic model"){
    #   output$summaryPlot <- renderPlot({
    #     ggplot(data=summaryDF,aes(x=Time))+
    #       geom_line(aes(y=qt_50), color = "#11772D",linetype=1, linewidth=1)+
    #       geom_ribbon(aes(ymin=qt_025, ymax=qt_975), fill = "#11772D", alpha = 0.2)+
    #       xlab("Time (Hour)")+
    #       xlim(0, timeLimit*24)+
    #       theme_bw()+
    #       scale_y_log10()+
    #       theme(legend.position = "none")+
    #       theme(axis.title.x = element_text(face = 'bold', size = 15),
    #             axis.title.y = element_text(face = 'bold', size = 15),
    #             axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
    #             axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
    #             strip.text.x = element_text(face = 'bold', size = 10))+
    #       geom_text(aes(x=timeLimit*24, y=unique(Threshold), label = "Reference"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
    #       annotate("segment", x=0, xend=timeLimit*24, y=Threshold, yend=Threshold, linetype="dashed", linewidth=1)+ 
    #       ylab(paste0("Viral Load (PFU/mL)"))
    #   })
    #   
    # }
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
        h6("Title: All dosing regimens summary")
      )
    })
    output$summaryPlan <- renderRHandsontable({
      rhandsontable(summaryDoseDF, width = 520, readOnly = TRUE, rowHeaders = NULL) %>%
        hot_cols(colWidths = c(80, 100, 100, 100, 100))
    })
    if(input$pdSelect == "PTA"){
      output$summaryPKTitle <- renderUI({
        tagList(
          h6("Title: Pharmacokinetics summary based on all dosing regimens")
        )
      })
      output$summaryPK <- renderRHandsontable({
        rhandsontable(summaryPKDF, width = 600, readOnly = TRUE, rowHeaders = NULL) %>%
          hot_cols(colWidths = c(80,80, 100, 100, 100, 100))
      })
    }
    if(input$pdSelect == "Mechanistic model"){
      output$summaryPKTitle <- renderUI({
        tagList(
          h6("Title: Viral dynamics summary based on all dosing regimens")
        )
      })
      output$summaryPK <- renderRHandsontable({
        rhandsontable(summaryPKDF, width = 520, readOnly = TRUE, rowHeaders = NULL) %>%
          hot_cols(colWidths = c(80, 100, 100, 100, 100))
      })
    }
  })
  
  #Loading dose UI control
  observeEvent(eventExpr = {
    buttons <- paste0("doseControl_",1:rv$keep_track)
    list_of_buttons = NULL
    for(var in buttons) {
      list_of_buttons <- append(list_of_buttons, input[[var]])
    }
    list_of_buttons
  }, {
    selectTab <- as.numeric(readr::parse_number(input$dosePanel))
    if(!input[[paste0("doseControl_", selectTab)]]){
      # updateNumericInput(session, paste0("init1_1_",selectTab), label = "Loading Dose (mg):", value = 5*input$bw)
      output[[paste0("ld_", selectTab)]] <- renderUI({
        numericInput((paste0("init1_1_", selectTab)), HTML("Loading Dose (mg): <br/><br/>"), value = controlFlow$currentDR$initial_dose*input$bw, min = 0, max = 30, step = 1)
      })
      numericInput("init1_1_1", "Loading Dose (mg/kg):", value = 5, min = 0, max = 30, step = 1)
      updateNumericInput(session, paste0("amt1_1_",selectTab), label = "Maintenance Dose (mg):", value = 5*input$bw)
    }else{
      output[[paste0("ld_", selectTab)]] <- renderUI({
        numericInput((paste0("init1_1_", selectTab)), "Loading Dose (mg/kg):", value = controlFlow$currentDR$initial_dose, min = 0, max = 30, step = 1)
      })
      updateNumericInput(session, paste0("amt1_1_",selectTab), label = "Maintenance Dose (mg/kg):", value = 5)
    }
    
    
  })
  
  observeEvent(input$modelSwitch, {
    if(input$modelSwitch == FALSE){
      if(input$drugNameInput != input$virusInput){
        drugTable <- controlFlow$displayTable[controlFlow$displayTable$Name==input$drugNameInput,]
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
        ecParameter <- ecParameter[((ecParameter$standard_type=='EC50'|ecParameter$standard_type=='IC50') & ecParameter$Name==input$drugNameInput),]
        ecParameter <- na.omit(ecParameter)
        
        if(nrow(ecParameter)!=0){
          choiceList <- median(ecParameter$standard_value)
          # choiceList <- exp(mean(log(ecParameter$standard_value)))
          
          ecParameter$value <- as.numeric(ecParameter$standard_value)*drugTable$full_MW[1]/1e3/1e3*(90/(100-90))^(sqrt(1)) # now is output EC90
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
          controlFlow$ecRecord <- dataRanges #the variable name needs to be updated
        }
        updateNumericInput(inputId = 'ec50', session = session,value = choiceList)
        
      }
    }else{
      modName <- paste0("./Model/mod_", input$modelSelection,".R")
      if(modName!="./Model/mod_.R"){
        source(modName)
      }else{
        return()
      }
      
      if(exists("mod_params") && exists("mod_meta")){
        # print(mod_meta$drug)
        #If the user selected the drug and the corresponding Model, then he supposes not to modify the model
        # updateSelectizeInput(session, inputId = 'drugNameInput', selected = toupper(mod_meta$drug))
        # updateNumericInput(session, inputId = "FBio",value = as.numeric(mod_params$theta[["tv.ka"]])) # [1] is the oral absorption
        updateNumericInput(session, inputId = "cl",value = as.numeric(mod_params$theta[["tv.CL"]])) #clearance
        updateNumericInput(session, inputId = "vdss",value = as.numeric(mod_params$theta[["tv.Vc"]])) #volume of distribution
      }
    }
  })
  
  observeEvent(input$modelSelection, {
    if(input$modelSwitch==FALSE){
      return()
    }

    modName <- paste0("./Model/mod_", input$modelSelection,".R")
    if(modName!="./Model/mod_.R"){
      source(modName)
    }else{
      return()
    }
    
    if(exists("mod_params") && exists("mod_meta")){
      # print(mod_meta$drug)
      #If the user selected the drug and the corresponding Model, then he supposes not to modify the model
      # updateSelectizeInput(session, inputId = 'drugNameInput', selected = toupper(mod_meta$drug))
      # updateNumericInput(session, inputId = "FBio",value = as.numeric(mod_params$theta[["tv.ka"]])) # [1] is the oral absorption
      updateNumericInput(session, inputId = "cl",value = as.numeric(mod_params$theta[["tv.CL"]])) #clearance
      updateNumericInput(session, inputId = "vdss",value = as.numeric(mod_params$theta[["tv.Vc"]])) #volume of distribution
    }
    # print(input$modelSelection)

  })
  
  observeEvent(input$logControl,{
    
    if(length(resultRecord$result) <= 3){
      return()
    }else{
      lapply(1:(rv$keep_track), function(tabNo){
        testDF <- resultRecord$result[[tabNo]]
        # tempLocal[[tabNo]] <<- testDF
        # 
        # output[[paste0("rltSummary", tabNo)]] <- renderbs4ValueBox({
        #   bs4ValueBox(
        #     value = HTML(paste("<b>Dosing Regimen Plan</b>", tabNo)),
        #     subtitle = rltSummaryText(input, tabNo),
        #     width = 12
        #     # ,icon = icon("fa fa-hospital-o")
        #     # ,href = "#"
        #   )
        # })
        output[[paste0("PK", tabNo)]] <- renderPlot({pkVisualise(testDF, input$logControl, input$targetEC)})
        # output[[paste0("PTASteady", tabNo)]] <- renderPlot({ptaVisualise(testDF, controlFlow)})
        # output[[paste0("minMaxPTATableTitle", tabNo)]] <- renderUI({
        #   tagList(
        #     h6(paste("Table: Minimum/Maximum PTA corresponding to observed",input$targetEC,"values"))
        #   )
        # })
        # output[[paste0("minMaxPTATable", tabNo)]] <- renderRHandsontable({
        #   rhandsontable(ptaTable(testDF, controlFlow), width = 450, rowHeaderWidth = 120,readOnly = TRUE) %>%
        #     hot_cols(c(2:4), valign='htRight') %>%
        #     hot_cols(colWidths = c(100, 80, 120))
        # })
      })
    }
    
  })
  
  session$onSessionEnded(function() {
    dbDisconnect(pppDB)
    stopApp()
  })
}