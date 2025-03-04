# define the plot function outside of the server
pkVisualise <- function(testDF){
  ggplot(data=testDF$concentration_qt,aes(x=Time))+
      geom_line(aes(y=qt_50), color = "#f46e32",linetype=1, size=1)+
      geom_text(aes(x=max(testDF$concentration_qt$Time), y=unique(testDF$ec50), label = "EC50"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
      geom_text(aes(x=max(testDF$concentration_qt$Time), y=unique(testDF$ec90), label = "EC90"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
      annotate("segment", x=0, xend=max(testDF$concentration_qt$Time), y=testDF$ec50, yend=testDF$ec50, linetype="dotted", size=1)+
      annotate("segment", x=0, xend=max(testDF$concentration_qt$Time), y=testDF$ec90, yend=testDF$ec90, linetype="dashed", size=1)+
      geom_ribbon(aes(ymin=qt_025, ymax=qt_975), fill = "#f46e32", alpha = 0.2)+
      scale_y_log10()+
      xlab("Time (Hour)")+
      ylab("Concentration (mg/L)")+
      theme_bw()+
      theme(legend.position = "none")+
      theme(axis.title.x = element_text(face = 'bold', size = 15),
            axis.title.y = element_text(face = 'bold', size = 15),
            axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 10))

}
ptaVisualise <- function(testDF){
  ggplot(data=testDF$pta90Steady,aes(x=Concentration))+
    geom_line(aes(y=PTA, group = Threshold, color = Threshold), linetype=1, size=1)+
    geom_point(aes(y=PTA,group = Threshold, color = Threshold), size=2)+
    xlab("EC90 (mg/L)")+
    ylab("PTA (%)")+
    theme_bw()+
    theme(
      legend.position = "None"
    )+
    theme(legend.text=element_text(size=11))+
    guides(color = guide_legend(title = "Efficacy threshold"))+
    ylim(-1,101)+
    xlim(0, max(testDF$pta90Steady$Concentration))+
    # scale_color_discrete(name = "Threshold", labels = c("50% fT ≥ EC90", "70% fT ≥ EC90", "90% fT ≥ EC90")) +
    theme(axis.title.x = element_text(face = 'bold', size = 15),
          axis.title.y = element_text(face = 'bold', size = 15),
          axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
          strip.text.x = element_text(face = 'bold', size = 10))
} 
ecVisualise <- function(testDF, controlFlow){
  widthTemp <- max(testDF$pta90Steady$Concentration)/10
  pk <- ggplot()+
    geom_histogram(data = controlFlow$ecHist,binwidth= widthTemp,position = "identity",
                   aes(value,after_stat(count),group = Virus, fill = Virus))+
    theme_bw()+
    xlim(0, max(testDF$pta90Steady$Concentration))+
    theme(legend.position = "none")+
    theme(axis.title.x = element_text(face = 'bold', size = 15),
          axis.title.y = element_text(face = 'bold', size = 15),
          axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
          strip.text.x = element_text(face = 'bold', size = 10),
    )+
    xlab("")
  return(pk)
}
ptaTable <- function(testDF){
  tempTable <- (testDF$ptaMinMax)
  tempTable$Concentration <- round(tempTable$Concentration, 4)
  colnames(tempTable)[1] <- "EC90 (mg/L)" # Here can be replaced by the target threshold
  colnames(tempTable)[2] <- "Value (%)"
  colnames(tempTable)[3] <- "Threshold (%)"
  rownames(tempTable) <- c("Maximum PTA", "Minimum PTA")
  
  rltTab <- datatable(tempTable
            # ,container = sketch
            , class = 'cell-border stripe'
  )
  return(rltTab)
}

# Define server logic required to draw a histogram
server <- function(input, output, session) {
  controlFlow <- reactiveValues()
  controlFlow$queryTable <- reactiveValues()
  controlFlow$pkTable <- reactiveValues()# this is new for getting pk value
  controlFlow$icTable <- reactiveValues()# this is new for getting ic50/ec50 values
  controlFlow$displayTable <- reactiveValues()
  controlFlow$vdss <- reactiveValues()
  controlFlow$cl <- reactiveValues()
  controlFlow$ecRecord <- reactiveValues()
  controlFlow$ecHist <- reactiveValues()
  controlFlow$virusList <- reactiveValues()
  controlFlow$omega <- c(0.2^2, 0.2^2) #c("est.vd", "est.cl")
  controlFlow$simulate <- reactiveValues()
  resultRecord <- reactiveValues()
  resultRecord$result <- reactiveValues()
  message.id <- NULL
  rv <- reactiveValues(keep_track = c(1)) # create one for checking the tab panel number
  rv$current_tab <- 1
  
  #locally load the connection of the database
  pppDB <- dbConnect(RSQLite::SQLite(), paste0(dirname(getwd()),"/R/Data/PPP_db.sqlite"))
  observe({
    controlFlow$virusList <- dbReadTable(pppDB, "Virus_Info")
    
    #virus name
    virusName <- paste(controlFlow$virusList$Virus.Name,"(",controlFlow$virusList$Virus,")")
    virusFamily <- controlFlow$virusList$Virus.Family %>% unique
    virusGroup <- controlFlow$virusList$Virus.Group %>% unique
    updateSelectizeInput(session, inputId = "virusInput", choices = sort(virusName))
    updateSelectizeInput(session, inputId = "virusFamilyInput", choices = c("No Viral Family"="", sort(virusFamily)))
    updateSelectizeInput(session, inputId = "virusGroupInput", choices = c("No Viral Group"="", sort(virusGroup)))
  })
  
  
  observeEvent(input$drugNameInput, {
    # if(input$modelSelection != ""){
    #   # 1902-2025: modify the drug selection and update the model list based on the drug selection
    #   # if the drug from selected model matches the drug selection, then no modifications.
    #   # if the drug from selected model is not matching the drug selection, then update the whole model list and show the drugbank data
    #   updateSelectizeInput(session, inputId = 'drugNameInput', selected = mod_meta$drug)
    #   return()
    # }
    
    if(input$drugNameInput != input$virusInput){
      drugTable <- controlFlow$displayTable[controlFlow$displayTable$Name==input$drugNameInput,]
      pkParameter <- controlFlow$pkTable[controlFlow$pkTable$Name==input$drugNameInput,]
      ecParameter <- controlFlow$icTable[controlFlow$icTable$Name==input$drugNameInput,]
      
      controlFlow$vdss <- NA
      if(nrow(pkParameter)!=0){
        controlFlow$vdss <- pkParameter$volume_of_distribution[1]
        controlFlow$omega[1] <- var(log(pkParameter$volume_of_distribution))
      }
      controlFlow$cl <- NA
      if(nrow(pkParameter)!=0){
        controlFlow$cl <- pkParameter$clearance[1] *60/1000
      }
      if(all(is.na(controlFlow$omega))){
        controlFlow$omega <- c(0.2^2, 0.2^2)
      }
      
      updateNumericInput(session = session, inputId = "vdss", value = controlFlow$vdss)
      updateNumericInput(session = session, inputId = "cl", value = controlFlow$cl)
      #update the pk/pd parameters
      choiceList <- c(50000)
      ecParameter <- ecParameter[((ecParameter$standard_type=='EC50'|ecParameter$standard_type=='IC50') & ecParameter$Name==input$drugNameInput),]
      # print(ecParameter)
      if(nrow(ecParameter)!=0){
        choiceList <- ecParameter$standard_value[1]
        
        ecParameter$value <- as.numeric(ecParameter$standard_value)*drugTable$full_MW[1]/1e3/1e3*(90/(100-90))^(sqrt(1)) # now is output EC90
        # print(ecParameter)
        controlFlow$ecHist <- ecParameter
        tempRange <- ecParameter %>% group_by(Virus) %>% group_split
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
    updateSelectizeInput(session, inputId = "virusInput", choices = c("All"="","New Virus" = NA,virusUpdateList))
    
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
    
    # print(any(grepl(paste(c(virus, virusTarget),collapse="|"), controlFlow$queryTable$virus_names)))
    controlFlow$displayTable <- controlFlow$queryTable[(grepl(paste(c(virus, virusTarget),collapse="|"), controlFlow$queryTable$virus_names)),]
    controlFlow$displayTable <- controlFlow$displayTable[,-c(3:5)]
    updateSelectizeInput(inputId = 'drugNameInput', session = session,choices = sort(unique(controlFlow$displayTable$Name)))
    
    output$drugCandidateTable <- renderDT({
      
      return(controlFlow$displayTable)
    },options = list(
      autoWidth = TRUE,
      columnDefs = list(list(width = '200px', targets = "_all"))
    ))
    #after getting the drug list
    controlFlow$pkTable <- dbReadTable(pppDB, "Drug_PK_Property")
    controlFlow$pkTable <- controlFlow$pkTable[controlFlow$pkTable$chembl_id %in% controlFlow$displayTable$chembl_id,]
    controlFlow$icTable <- dbReadTable(pppDB, "Bioassay_Virus_Drug")
    #filter drugs
    controlFlow$icTable <- controlFlow$icTable[controlFlow$icTable$chembl_id %in% controlFlow$displayTable$chembl_id,]
    #filter virus or virus family
    controlFlow$icTable <- controlFlow$icTable[(grepl(paste(c(virus, virusTarget),collapse="|"), controlFlow$icTable$Virus)),]
    controlFlow$icTable <- controlFlow$icTable[,-c(3:7,11:25)]
    controlFlow$icTable <- unique(controlFlow$icTable)

    output$drugPKTable <- renderDT({
      
      return(controlFlow$pkTable)
    },options = list(
      autoWidth = TRUE,
      columnDefs = list(list(width = '200px', targets = "_all"))
    ))
    output$drugICTable <- renderDT({
      
      return(controlFlow$icTable)
    },options = list(
      autoWidth = TRUE,
      columnDefs = list(list(width = '200px', targets = "_all"))
    ))
  })
  
  observeEvent(input$addDosingRegimen, {
    
    tabNo <- rv$keep_track+1
    if(tabNo>5){
      showNotification("Error: The maximum number of dosing regimen plan is 5.", duration = 15, type = "error", session = session)
      return()
    }
    
    insertTab(inputId = "dosePanel", 
              tab = tabPanel(paste("Plan", tabNo),
                             fluidRow(
                               column(6,
                                      numericInput((paste0("init1_1_", tabNo)), "Loading Dose (mg/kg):", value = 5, min = 0, max = 30, step = 1),
                                      numericInput((paste0("D1_", tabNo)),"Duration (day):",min = 1, max = 6, value = 6,step = 1)
                               )
                               ,column(6,
                                      numericInput((paste0("amt1_1_", tabNo)),"Maintenance Dose (mg/kg):", min = 0, max = 30, value = 5, step = 1),
                                      numericInput((paste0("ii1_", tabNo)),"Dosing Interval (h):",min = 1, max = 24,value=24, step=1)
                               )
                             )
              ),
              target = paste("Plan", tabNo-1), 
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
    
    removeTab(inputId = "dosePanel",target = paste("Plan", tabNo), session = session)
    
    rv$keep_track <- rv$keep_track-1
  })
  
  ## All conditional Panel Input here 
  output$pdTargetPanelEmpirical <- renderUI({
    tagList(
      numericInput(inputId = session$ns("emax"), "Emax (%)", 100, min = 0, max = 100)
      ,numericInput(inputId = session$ns('ec50'),'EC50 or IC50 (nmol/L)',value =50000)
    )
  })
  output$pdTargetPanelMechanistic <- renderUI({
    tagList(
      helpText("this will show the viral load input. ")
    )
  })
  output$modelSelectPanel <- renderUI({
    tagList(
      fluidRow(
        # helpText("this will show to input one numeric to square"),
        # column(
        #   width = 6,
          selectizeInput(inputId = session$ns('modelSelection'),
                         width = "100%",
                         multiple = FALSE,
                         label = 'Model Library',
                         choices = c("Select" = "",'Abacavir-Fauchet 2014-Pregnant Women' = "Abacavir_Fauchet_2014")
          )
        # ) # end of column 1
        # ,column(
        #   width = 6,
        #   div(
        #     style = "display: flex; justify-content: center; align-items: flex-end; height: 100%;",
        #     actionButton(
        #       inputId = "displayPKDetail", 
        #       label = "Detailed Model", 
        #       icon = tags$i(class = "fa-solid fa-plus"),
        #       style = "color: #fff; background-color: #001158; border-color: #001158; height: 60px; width: 120px; font-size: 16px;",
        #       class = 'btn-primary'
        #     )#end of actionButton
        #   )
        # )#end of column 2
      )
      
    )
  })
  ## End of the conditional Panel
  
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
    if(!(any(is.numeric(c(input$vdss,input$cl,input$ec50))))||any(is.na(c(input$vdss,input$cl,input$ec50)))){
      
      showNotification("Error: Volume of Distribution, Clearance or EC50 is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Volume of Distribution, Clearance or EC50 need to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    # print(is.null(input$modelSelection))
    if(!is.null(input$modelSelection) && input$modelSelection == ""){
      showNotification("Error: PK/PD model is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("A model needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    # set up the output tabSetPanel: displayMain
    # and generate the simulation results
    if((rv$keep_track) > 1){
      #remove all tabs before
      if(rv$current_tab>1){
        for (tabNo in 2:rv$current_tab){
          removeTab(inputId = "displayMain",target = paste("Plan", tabNo), session = session)
        }
      }
      
      for (tabNo in 2:(rv$keep_track)){
        insertTab(inputId = "displayMain", 
                  tab = tabPanel(title = paste("Plan", tabNo),
                                 br(),
                                 fluidRow(
                                   box(width = 6,collapsible = FALSE,title = "Pharmacokinetics",
                                       status = "navy",
                                       solidHeader = TRUE,
                                       sidebar = boxSidebar(
                                         id = paste0("pkSidebar", tabNo),
                                         width = 25,
                                         materialSwitch(inputId = paste0("logControl", tabNo), label = "Log10",inline = TRUE, value = TRUE,
                                                        status = "warning")
                                       ),
                                       
                                       shinycssloaders::withSpinner(
                                         
                                         plotOutput(paste0("PK", tabNo),height="400px")
                                       )
                                   ),
                                   box(width = 6,collapsible = FALSE,title = "Probability of Target Attainment",
                                       status = "olive",
                                       solidHeader = TRUE,
                                       sidebar = boxSidebar(
                                         id = paste0("pdSidebar", tabNo),
                                         width = 25
                                       ),
                                       shinycssloaders::withSpinner(
                                         DT::DTOutput(paste0("minMaxPTATable", tabNo))
                                       ),
                                       hr(),
                                       plotOutput(paste0("ECHist", tabNo),height = "120px"),
                                       shinycssloaders::withSpinner(
                                         plotOutput(paste0("PTASteady", tabNo))
                                       )
                                       
                                   )
                                 )
                  ),
                  target = paste("Plan", tabNo-1), 
                  position = "after", 
                  select = FALSE,
                  session = session)
        
      }# end of the for loop for rv tab
      rv$current_tab <- rv$keep_track
      lapply(1:(rv$keep_track), function(tabNo){
        testDF <- pkpdSimulationDynamic(input,output,controlFlow, tabNo)
        resultRecord$result[[paste0(tabNo)]] <- testDF
        output[[paste0("PK", tabNo)]] <- renderPlot({pkVisualise(testDF)})
        output[[paste0("PTASteady", tabNo)]] <- renderPlot({ptaVisualise(testDF)})
        output[[paste0("ECHist", tabNo)]] <- renderPlot({
          if(nrow(controlFlow$ecHist)==0){
            return()
          }
          ecVisualise(testDF, controlFlow)
        })
        output[[paste0("minMaxPTATable", tabNo)]] <- renderDT({
          ptaTable(testDF)
        },options = list(
          autoWidth = TRUE,
          columnDefs = list(list(width = '200px', targets = "_all"))
        ))
      })
      
    }else{
      if(rv$current_tab>1){
        for (tabNo in 2:rv$current_tab){
          removeTab(inputId = "displayMain",target = paste("Plan", tabNo), session = session)
        }
      }
      testDF <- c()
      tabNo <- 1
      testDF <- pkpdSimulationDynamic(input,output,controlFlow, tabNo)
      resultRecord$result[[paste0(tabNo)]] <- testDF

      output[[paste0("PK", tabNo)]] <- renderPlot({pkVisualise(testDF)})
      output[[paste0("PTASteady", tabNo)]] <- renderPlot({ptaVisualise(testDF)})
      output[[paste0("ECHist", tabNo)]] <- renderPlot({
        if(nrow(controlFlow$ecHist)==0){
          return()
        }
        ecVisualise(testDF, controlFlow)
      })
      output[[paste0("minMaxPTATable", tabNo)]] <- renderDT({
        ptaTable(testDF)
      },options = list(
        autoWidth = TRUE,
        columnDefs = list(list(width = '200px', targets = "_all"))
      ))
    }
    
  })
  
  observeEvent(input$modelSwitch, {
    if(input$modelSwitch == FALSE){
      if(input$drugNameInput != input$virusInput){
        drugTable <- controlFlow$displayTable[controlFlow$displayTable$Name==input$drugNameInput,]
        # print(a)
        #       ec50List <- dbGetQuery(pppDB, paste("SELECT
        #       bio.chembl_id,
        #       bio.standard_type AS Type,
        #       bio.standard_value AS Value,
        #       bio.standard_units AS Units,
        #       bio.Virus AS Virus
        # FROM
        #     Bioassay_Virus_Drug bio
        # WHERE
        #     bio.chembl_id LIKE '%", drugTable$chembl_id,"%'
        #     OR bio.Name LIKE '%", drugTable$Name,"%';"))
        #       print(head(ec50List))
        pkParameter <- controlFlow$pkTable[controlFlow$pkTable$Name==input$drugNameInput,]
        ecParameter <- controlFlow$icTable[controlFlow$icTable$Name==input$drugNameInput,]
        
        controlFlow$vdss <- NA
        if(nrow(pkParameter)!=0){
          controlFlow$vdss <- pkParameter$volume_of_distribution[1]
          controlFlow$omega[1] <- var(log(pkParameter$volume_of_distribution))
        }
        controlFlow$cl <- NA
        if(nrow(pkParameter)!=0){
          controlFlow$cl <- pkParameter$clearance[1] *60/1000
          # controlFlow$omega[2] <- var(log(pkParameter$clearance *60/1000 ))
        }
        if(all(is.na(controlFlow$omega))){
          controlFlow$omega <- c(0.2^2, 0.2^2)
        }
        
        updateNumericInput(session = session, inputId = "vdss", value = controlFlow$vdss)
        updateNumericInput(session = session, inputId = "cl", value = controlFlow$cl)
        #update the pk/pd parameters
        choiceList <- c(50000)
        ecParameter <- ecParameter[((ecParameter$standard_type=='EC50'|ecParameter$standard_type=='IC50') & ecParameter$Name==input$drugNameInput),]
        # print(ecParameter)
        if(nrow(ecParameter)!=0){
          choiceList <- mean(ecParameter$standard_value)
          
          ecParameter$value <- as.numeric(ecParameter$standard_value)*drugTable$full_MW[1]/1e3/1e3
          # print(ecParameter)
          tempRange <- ecParameter %>% group_by(Virus) %>% group_split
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
    }
  })
  
  observeEvent(input$modelSelection, {
    if(input$modelSwitch==FALSE){
      return()
    }
    
    modName <- paste0("./mod_", input$modelSelection,".R")
    if(modName!="./mod_.R"){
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
    if(length(controlFlow$simulate)<=3){
      return()
    }else{
      testDF <- controlFlow$simulate
      output$PK <- renderPlot({

        pk <- ggplot(data=testDF$concentration_qt,aes(x=Time))+
          # facet_wrap(~site, nrow = 2)+
          geom_line(aes(y=qt_50), color = "#f46e32",linetype=1, size=1)+
          geom_text(aes(x=max(testDF$concentration_qt$Time), y=testDF$ec50, label = "EC50"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
          geom_text(aes(x=max(testDF$concentration_qt$Time), y=testDF$ec90, label = "EC90"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
          annotate("segment", x=0, xend=max(testDF$concentration_qt$Time), y=testDF$ec50, yend=testDF$ec50, linetype="dotted", size=1)+
          annotate("segment", x=0, xend=max(testDF$concentration_qt$Time), y=testDF$ec90, yend=testDF$ec90, linetype="dashed", size=1)+
          geom_ribbon(aes(ymin=qt_025, ymax=qt_975), fill = "#f46e32", alpha = 0.2)+
          # geom_histogram(data = controlFlow$ecHist, aes(value,after_stat(density), colour = Virus))
          xlab("Time (Hour)")+
          # ylab("Concentration (ug/ml)")+
          ylab("Concentration (mg/L)")+
          # ylim(-1,101)+
          theme_bw()+
          theme(legend.position = "none")+
          theme(axis.title.x = element_text(face = 'bold', size = 15),
                axis.title.y = element_text(face = 'bold', size = 15),
                axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
                axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
                strip.text.x = element_text(face = 'bold', size = 10))
        
        if(input$logControl){
          pk <- pk + scale_y_log10()
          pk <- pk + ylab("log10 Concentration (mg/L)")
        }
        return(pk)
      })
    }
    
  })
  
  session$onSessionEnded(function() {
    dbDisconnect(pppDB)
    stopApp()
  })
}