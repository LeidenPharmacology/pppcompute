fmt<-function(x){format(x,nsmall = 2,scientific = FALSE)}

rltSummaryText <- function(input, tabNo){
  # tempText <- HTML(paste("The dosing regimen includes:",
  #                        "<ul>",
  #                        "<li>Loading dose: ", input$init1_1_1*input$bw," mg;</li>",
  #                        "<li>Maintenance dose: ",input$amt1_1_1*input$bw," mg;</li>",
  #                        "<li>Dosing interval: ", input$ii1_1," hours;</li>",
  #                        "<li>Treatment duration: ", input$D1_1," days;</li>",
  #                        "</ul>"))
  tempText <- HTML(paste("The dosing regimen includes:",
                         "<ul>",
                         "<li>Loading dose: ", input[[paste0("init1_1_", tabNo)]]*input$bw," mg; 
                         Maintenance dose: ",input[[paste0("amt1_1_", tabNo)]]*input$bw," mg;
                         Dosing interval: ", input[[paste0("ii1_", tabNo)]]," hours;
                         Treatment duration: ", input[[paste0("D1_", tabNo)]]," days;</li>",
                         "</ul>"))
  return(tempText)
}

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
ptaVisualise <- function(testDF, controlFlow){
  
  tempDF <- testDF$pta90Steady
  if(controlFlow$ecSelect == "EC50"){
    tempDF <- testDF$pta50Steady
  }
  p1 <- ggplot(data=tempDF,aes(x=Concentration))+
    geom_line(aes(y=PTA, group = Threshold, color = Threshold), linetype=1, size=1)+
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
    # scale_y_discrete(name = fmt_dcimals(2))+
    # scale_y_continuous(labels = fmt)+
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
  tempTable$Concentration <- (tempTable$Concentration)
  
  colnames(tempTable)[1] <- paste0(controlFlow$ecSelect, " (mg/L)") # Here can be replaced by the target threshold
  colnames(tempTable)[2] <- "Value (%)"
  colnames(tempTable)[3] <- "Target"
  rownames(tempTable) <- c("Maximum PTA", "Minimum PTA")
  
  # rltTab <- rhandsontable(tempTable, rowHeaders = NULL, width = 550, height = 300) %>%
  #   hot_col("EC90 (mg/L)", format = "0.0000") %>%
  #   hot_col("Value (%)", format = "0.0000") %>%
  #   hot_col("Threshold (%)", )
  rltTab <- tempTable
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
  controlFlow$ecHist <- reactiveValues() # this is parameter containing EC90 values
  controlFlow$ec50Hist <- reactiveValues()
  controlFlow$virusList <- reactiveValues()
  controlFlow$omega <- c(0.2^2, 0.2^2) #c("est.vd", "est.cl")
  controlFlow$simulate <- reactiveValues()
  controlFlow$ecSelect <- reactiveValues()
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
    updateSelectizeInput(session, inputId = "virusFamilyInput", choices = c("No Viral Family"="", sort(virusFamily)))
    updateSelectizeInput(session, inputId = "virusGroupInput", choices = c("No Viral Group"="", sort(virusGroup)))
  })
  
  observeEvent(input$drugNameInput, {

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
        controlFlow$cl <- pkParameter$clearance[1]
        controlFlow$omega[2] <- var(log(pkParameter$clearance))
      }
      if(all(is.na(controlFlow$omega))){
        controlFlow$omega <- c(0.2^2, 0.2^2)
      }
      
      updateNumericInput(session = session, inputId = "vdss", value = controlFlow$vdss)
      updateNumericInput(session = session, inputId = "cl", value = controlFlow$cl)
      #update the pk/pd parameters
      choiceList <- c(50000)
      ecParameter <- ecParameter[((ecParameter$standard_type=='EC50'|ecParameter$standard_type=='IC50') & ecParameter$Name==input$drugNameInput),]

      if(nrow(ecParameter)!=0){
        choiceList <- ecParameter$standard_value[1]
        ecParameter$value <- as.numeric(ecParameter$standard_value)*drugTable$full_MW[1]/1e3/1e3 # now is output EC50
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
      column(12,
             fluidRow(
               selectizeInput("targetThreshold", label = "fT", 
                              choices = c("50%" = 0.5, "60%" = 0.6, "70%" = 0.7, "80%" = 0.8, "90%" = 0.9),width = "47%"),
               strong(h6(HTML(paste("<br/><br/><br/> ≥")))),
               selectizeInput("targetEC", label = "PD Parameter", 
                              choices = c("EC50", "EC90"),selected = "EC90", width = "50%"),
               
             )
      )
      ,conditionalPanel("input.targetEC == 'EC90' || input.targetEC == 'EC50'", uiOutput("hillPanel"))
    )
  })
  output$hillPanel <- renderUI({
    tagList(
      column(12,
             fluidRow(
               numericInput(inputId = session$ns("hill"), "Emax Hill Parameter", 1, min = 0, width = "100%")# Hill added after the EC90
             )
      )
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
          selectizeInput(inputId = session$ns('modelSelection'),
                         width = "100%",
                         multiple = FALSE,
                         label = 'Model Library',
                         choices = c("Select" = "",
                                     'Abacavir-Fauchet 2014-Pregnant Women' = "Abacavir_Fauchet_2014",
                                     'Tenofovir-Kawuma 2023-HIV patient' = "Tenofovir_Kawuma_2023")
          )
      )
      
    )
  })
  output$summaryDisplay <- renderUI({
    tagList(
      h5("Welcome to PPP-COMPUTE demo.\n Please leave your comments.")
    )
  })
  # output$minMaxPTATableTitle1 <- renderUI({
  #   tagList(
  #     h6("Table: Minimum/Maximum PTA corresponding to observed EC90 values")
  #   )
  # })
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
    if(!(any(is.numeric(c(input$vdss,input$cl))))||any(is.na(c(input$vdss,input$cl)))){
      
      showNotification("Error: Volume of Distribution or Clearance is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Volume of Distribution or Clearance need to be provided."),easyClose = TRUE, size = "l"))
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
          removeTab(inputId = "displayMain",target = paste("Plan", tabNo), session = session)
        }
      }
      tempLocal <- c()
      for (tabNo in 2:(rv$keep_track)){
        insertTab(inputId = "displayMain", 
                  tab = tabPanel(title = paste("Plan", tabNo),
                                 br(),
                                 fluidRow(
                                   box(width = 12,collapsible = FALSE,title = "Pharmacokinetics",
                                       status = "navy",
                                       solidHeader = TRUE,
                                       # br(),
                                       sidebar = boxSidebar(
                                         id = "pkSidebar",
                                         width = 25,
                                         materialSwitch(inputId = "logControl", label = "Log10",inline = TRUE, value = TRUE,
                                                        status = "warning")
                                       ),
                                       fluidRow(
                                         column(8,
                                                shinycssloaders::withSpinner(
                                                  
                                                  plotOutput(paste0("PK", tabNo),height="280px")
                                                )
                                         ),
                                         column(4,
                                                bs4ValueBoxOutput(paste0("rltSummary", tabNo), width = 12)
                                         )
                                       )
                                       
                                       
                                   ),
                                   
                                   
                                   box(width = 12,collapsible = FALSE,title = "Probability of Target Attainment",
                                       status = "olive",
                                       solidHeader = TRUE,
                                       sidebar = boxSidebar(
                                         id = "pdSidebar",
                                         width = 25
                                       ),
                                       fluidRow(
                                         column(8,
                                                h6("Figure: PTA based on the free drug plasma concentration"),
                                                shinycssloaders::withSpinner(
                                                  plotOutput(paste0("PTASteady", tabNo),height="350px")
                                                )
                                                # ,plotOutput(paste0("ecHist", tabNo),height="100px")
                                         ),
                                         column(4,
                                                # h6("Table: Minimum/Maximum PTA corresponding to observed EC90 values"),
                                                uiOutput(paste0("minMaxPTATableTitle", tabNo)),
                                                # Here is the general title for adding the free/total drug title 
                                                # conditionalPanel("input.proteinBinding == NA", uiOutput("ptaPlotNote")),
                                                # h6(paste("PTA based on the free drug plasma concentration")),
                                                shinycssloaders::withSpinner(
                                                  rHandsontableOutput(paste0("minMaxPTATable", tabNo))
                                                )
                                         )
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
        tempLocal[[tabNo]] <<- testDF
        
        output[[paste0("rltSummary", tabNo)]] <- renderbs4ValueBox({
          bs4ValueBox(
            value = HTML(paste("<b>Dosing Regimen Plan</b>", tabNo)),
            subtitle = rltSummaryText(input, tabNo),
            width = 12
            # ,icon = icon("fa fa-hospital-o")
            # ,href = "#"
          )
        })
        output[[paste0("PK", tabNo)]] <- renderPlot({pkVisualise(testDF)})
        output[[paste0("PTASteady", tabNo)]] <- renderPlot({ptaVisualise(testDF, controlFlow)})
        output[[paste0("minMaxPTATableTitle", tabNo)]] <- renderUI({
          tagList(
            h6(paste("Table: Minimum/Maximum PTA corresponding to observed",input$targetEC,"values"))
          )
        })
        output[[paste0("minMaxPTATable", tabNo)]] <- renderRHandsontable({
          rhandsontable(ptaTable(testDF, controlFlow), width = 450, rowHeaderWidth = 120,readOnly = TRUE) %>%
            hot_cols(c(2:4), valign='htRight') %>%
            hot_cols(colWidths = c(100, 80, 120))
        })
      })
      resultRecord$result <- tempLocal
    }else{
      
      if(rv$current_tab>1){
        for (tabNo in 2:rv$current_tab){
          removeTab(inputId = "displayMain",target = paste("Plan", tabNo), session = session)
        }
      }
      testDF <- c()
      tempLocal <- c()
      tabNo <- 1
      # print("before pkpd")
      testDF <- pkpdSimulationDynamic(input,output,controlFlow, tabNo)
      # print("here")
      tempLocal[[1]] <- testDF
      resultRecord$result <- tempLocal
      
      output[[paste0("rltSummary", tabNo)]] <- renderbs4ValueBox({
        bs4ValueBox(
          value = HTML(paste("<b>Dosing Regimen Plan</b>", tabNo)),
          subtitle = rltSummaryText(input, tabNo),
          width = 12
          # ,icon = icon("fa fa-hospital-o")
        )
      })
      output[[paste0("PK", tabNo)]] <- renderPlot({pkVisualise(testDF)})
      output[[paste0("PTASteady", tabNo)]] <- renderPlot({ptaVisualise(testDF, controlFlow)})
      output[[paste0("minMaxPTATableTitle", tabNo)]] <- renderUI({
        tagList(
          h6(paste("Table: Minimum/Maximum PTA corresponding to observed",input$targetEC,"values"))
        )
      })
      output[[paste0("minMaxPTATable", tabNo)]] <- renderRHandsontable({
        rhandsontable(ptaTable(testDF, controlFlow), width = 450, rowHeaderWidth = 120,readOnly = TRUE) %>%
          hot_cols(c(2:4), valign='htRight') %>%
          hot_cols(colWidths = c(100, 80, 120))
      })
      
    }
    
    #plot on the summary page
    output$summaryDisplay <- renderUI({NULL})
    summaryDF <- c()
    for(i in 1:length(resultRecord$result)){
      tempDF <- resultRecord$result[[(i)]]$ptaMinMax
      tempDF$plan <- rep(paste("Plan", i), nrow(resultRecord$result[[(i)]]$ptaMinMax))
      tempDF$fill <- c("Max PTA", "Min PTA")
      tempDF <- as_tibble(tempDF)
      summaryDF <- rbind(summaryDF, tempDF)
    }
    summaryDF <- as_tibble(summaryDF)

    output$summaryPlot <- renderPlot({
      ggplot(summaryDF, aes(x = plan, y = PTA, fill = fill)) +
        geom_col(width = 0.8, position = position_dodge(0.9)) +
        labs(x = "Dosing Regimen",
             y = "PTA (%)") +
        ylim(0,100)+
        theme_bw() +
        scale_fill_brewer(palette = "Set2")+
        theme(axis.title.x = element_text(face = 'bold', size = 15),
              axis.title.y = element_text(face = 'bold', size = 15),
              axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
              axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
              strip.text.x = element_text(face = 'bold', size = 10),legend.position="none")
    })
    output$summaryPlan <- renderUI({
      # print(input$displayMain)
      tempText <- lapply(1:length(resultRecord$result), function(tabNo) {
        bs4ValueBox(
          value = HTML(paste("<b>Dosing Regimen Plan</b>", tabNo)),
          subtitle = rltSummaryText(input, tabNo),
          width = 12
        )
      })
      
      # Use a tagList to combine all outputs
      do.call(tagList, tempText)
    })
  })
  
  observeEvent(input$modelSwitch, {
    if(input$modelSwitch == FALSE){
      if(input$drugNameInput != input$virusInput){
        drugTable <- controlFlow$displayTable[controlFlow$displayTable$Name==input$drugNameInput,]
        # ec50List <- dbGetQuery(pppDB, paste("SELECT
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
          controlFlow$cl <- pkParameter$clearance[1]
          controlFlow$omega[2] <- var(log(pkParameter$clearance))
        }
        if(all(is.na(controlFlow$omega))){
          controlFlow$omega <- c(0.2^2, 0.2^2)
        }
        
        updateNumericInput(session = session, inputId = "vdss", value = controlFlow$vdss)
        updateNumericInput(session = session, inputId = "cl", value = controlFlow$cl)
        #update the pk/pd parameters
        choiceList <- c(50000)
        ecParameter <- ecParameter[((ecParameter$standard_type=='EC50'|ecParameter$standard_type=='IC50') & ecParameter$Name==input$drugNameInput),]
        if(nrow(ecParameter)!=0){
          choiceList <- mean(ecParameter$standard_value)
          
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