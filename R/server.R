# Define server logic required to draw a histogram
server <- function(input, output, session) {
  controlFlow <- reactiveValues()
  controlFlow$queryTable <- reactiveValues()
  controlFlow$pkTable <- reactiveValues()# this is new for getting pk value
  controlFlow$icTable <- reactiveValues()# this is new for getting ic50/ec50 values
  controlFlow$displayTable <- reactiveValues()
  controlFlow$vdss <- reactiveValues()
  controlFlow$cl <- reactiveValues()
  controlFlow$ec50 <- reactiveValues()
  controlFlow$virusList <- reactiveValues()
  controlFlow$omega <- c(0.2^2, 0.2^2) #c("est.vd", "est.cl")
  controlFlow$simulate <- reactiveValues()
  message.id <- NULL
  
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
    if(input$modelSelection != ""){
      # 1902-2025: modify the drug selection and update the model list based on the drug selection
      # if the drug from selected model matches the drug selection, then no modifications.
      # if the drug from selected model is not matching the drug selection, then update the whole model list and show the drugbank data
      
      return()
    }
    
    
    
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
        output$vdPlot <- renderPlot({
          vdNo = c(1:nrow(pkParameter))
          ggplot(data=pkParameter, aes(x=vdNo, y=volume_of_distribution)) +
            geom_bar(stat="identity",
                     width=0.8,
                     fill = "#7D8BE0")+
            xlab("Number")+
            ylab("Volume of Distribution (L)")
        })
      }
      controlFlow$cl <- NA
      if(nrow(pkParameter)!=0){
        controlFlow$cl <- pkParameter$clearance[1] *60/1000
        # controlFlow$omega[2] <- var(log(pkParameter$clearance *60/1000 ))
        output$clPlot <- renderPlot({
          vdNo = c(1:nrow(pkParameter))
          ggplot(data=pkParameter, aes(x=vdNo, y=clearance)) +
            geom_bar(stat="identity",
                     width=0.8,
                     fill = "#7D8BE0")+
            xlab("Number")+
            ylab("Clearance (L/Hour)")
        })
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
        
        ecParameter$value <- as.numeric(ecParameter$standard_value)*drugTable$full_MW[1]/1e3/1e3
        print(ecParameter)
        tempRange <- ecParameter %>% group_by(Virus) %>% group_split
        tempStart <- c()
        tempEnd <- c()
        tempVirus <- c()
        for(z in 1:length(tempRange)){
          #change ec50 to ec90
          tempStart <- append(tempStart, min(tempRange[[z]]$value)*9)
          tempEnd <- append(tempEnd, max(tempRange[[z]]$value)*9)
          tempVirus <- append(tempVirus, unique(tempRange[[z]]$Virus))
        }
        
        dataRanges <- data.frame(
          from=tempStart,
          to=tempEnd,
          Virus = tempVirus
        )
        controlFlow$ec50 <- dataRanges
        
        output$ecPlot <- renderPlot({
          vdNo = c(1:nrow(ecParameter))
          ggplot(data=ecParameter, aes(x=vdNo, y=value, fill = Virus)) +
            geom_bar(stat="identity",
                     width=0.9)+
            xlab("Number")+
            ylab("EC50/IC50 (mg)")
        })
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
    updateSelectizeInput(session, inputId = "virusInput", choices = c("All"="",virusUpdateList))
    
  })
  
  observeEvent(any(c(input$virusInput!="", input$virusFamilyInput!="")), {
    virus <- sub("\\ \\(.*", "", input$virusInput)
    virusTarget <- ""
    if(virus==""){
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
    # if(is.null(nrow(controlFlow$pkTable))){
    controlFlow$pkTable <- dbReadTable(pppDB, "Drug_PK_Property")
    controlFlow$pkTable <- controlFlow$pkTable[controlFlow$pkTable$chembl_id %in% controlFlow$displayTable$chembl_id,]
    # controlFlow$pkTable <- controlFlow$pkTable %>% select(Name) %>% arrange
    # }
    # if(is.null(nrow(controlFlow$icTable))){
    controlFlow$icTable <- dbReadTable(pppDB, "Bioassay_Virus_Drug")
    #filter drugs
    controlFlow$icTable <- controlFlow$icTable[controlFlow$icTable$chembl_id %in% controlFlow$displayTable$chembl_id,]
    #filter virus or virus family
    controlFlow$icTable <- controlFlow$icTable[(grepl(paste(c(virus, virusTarget),collapse="|"), controlFlow$icTable$Virus)),]
    controlFlow$icTable <- controlFlow$icTable[,-c(3:7,11:25)]
    controlFlow$icTable <- unique(controlFlow$icTable)
    # controlFlow$icTable <- controlFlow$icTable %>% select(Name) %>% arrange
    # }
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
  
  # observeEvent(input$drugCandidateTable_rows_selected, {
  #   print(input$drugCandidateTable_rows_selected)
  # })
  
  observeEvent(input$submitRefModel, {
    # There is a problem needs to find the PK parameters and EC50. 
    # PK already included in the meta data from the model file.
    # !!!EC50 is not included. 
    testDF <- pkpdSimulation(input,output,controlFlow)
    controlFlow$simulate <- testDF
    output$PK <- renderPlot({
      tu <- 1
      cu <- 1
      pk <- ggplot(data=testDF$concentration_qt,aes(x=Time))+
        # facet_wrap(~site, nrow = 2)+
        geom_line(aes(y=qt_50/cu), color = "#f46e32",linetype=1, size=1)+
        geom_text(aes(x=max(testDF$concentration_qt$Time), y=testDF$ec50, label = "EC50"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
        geom_text(aes(x=max(testDF$concentration_qt$Time), y=testDF$ec90, label = "EC90"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
        annotate("segment", x=0, xend=max(testDF$concentration_qt$Time), y=testDF$ec50, yend=testDF$ec50, linetype="dotted", size=1)+
        annotate("segment", x=0, xend=max(testDF$concentration_qt$Time), y=testDF$ec90, yend=testDF$ec90, linetype="dashed", size=1)+
        geom_ribbon(aes(ymin=qt_025/cu, ymax=qt_975/cu), fill = "#f46e32", alpha = 0.2)+
        scale_y_log10()+
        xlab("Time (Hour)")+
        # ylab("Concentration (ug/ml)")+
        ylab("Concentration (mg/L)")+
        theme_bw()+
        theme(legend.position = "none")+
        theme(axis.title.x = element_text(face = 'bold', size = 15),
              axis.title.y = element_text(face = 'bold', size = 15),
              axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
              axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
              strip.text.x = element_text(face = 'bold', size = 10))
      
      return(pk)
    })
    
    # output$PD <- renderPlot({
    #   tu <- 1
    #   cu <- 1
    #   pd <- ggplot(data=testDF$pta90,aes(x=Concentration))+
    #     # facet_wrap(~site, nrow = 2)+
    #     geom_line(aes(y=PTA, group = Threshold, color = Threshold), linetype=1, size=1)+
    #     geom_point(aes(y=PTA,group = Threshold, color = Threshold), size=2)+
    #     # geom_ribbon(aes(ymin=qt_025/cu, ymax=qt_975/cu), fill = "#2CA02C", alpha = 0.2)+
    #     xlab("EC90 (mg/L)")+
    #     ylab("PTA (%)")+
    #     theme_bw()+
    #     theme(
    #       # legend.position = c(.1, .1),
    #       legend.justification = c("left", "bottom")
    #       # legend.box.just = "right",
    #       # legend.margin = margin(6, 6, 6, 6)
    #     )+
    #     theme(legend.text=element_text(size=11))+
    #     guides(color = guide_legend(title = "Efficacy threshold"))+
    #     # scale_x_continuous("EC90 (mg)", breaks = unique(testDF$pta90$Concentration),
    #     #                  labels = round(unique(testDF$pta90$Concentration), 2)
    #     #                  )+
    #     scale_color_discrete(name = "Threshold", labels = c("50% fT ≥ EC90", "70% fT ≥ EC90", "90% fT ≥ EC90")) +
    #     theme(axis.title.x = element_text(face = 'bold', size = 15),
    #           axis.title.y = element_text(face = 'bold', size = 15),
    #           axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
    #           axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
    #           strip.text.x = element_text(face = 'bold', size = 10))
    #   return(pd)
    # })
    
    # print("checking ec50")
    # print(controlFlow$ec50)
    output$PTASteady <- renderPlot({
      tu <- 1
      cu <- 1
      pd <- ggplot(data=testDF$pta90Steady,aes(x=Concentration))+
        # facet_wrap(~site, nrow = 2)+
        geom_line(aes(y=PTA, group = Threshold, color = Threshold), linetype=1, size=1)+
        geom_point(aes(y=PTA,group = Threshold, color = Threshold), size=2)+
        # geom_ribbon(aes(ymin=qt_025/cu, ymax=qt_975/cu), fill = "#2CA02C", alpha = 0.2)+
        xlab("EC90 (mg/L)")+
        ylab("PTA (%)")+
        theme_bw()+
        theme(
          # legend.position = c(.1, .1),
          legend.justification = c("left", "bottom")
          # legend.box.just = "right",
          # legend.margin = margin(6, 6, 6, 6)
        )+
        # annotate("rect", xmin = controlFlow$ec50$from, xmax = controlFlow$ec50[1,]$to, ymin = -Inf, ymax = Inf, alpha = 0.2)+
        theme(legend.text=element_text(size=11))+
        guides(color = guide_legend(title = "Efficacy threshold"))+
        # scale_x_continuous("EC90 (mg)", breaks = unique(testDF$pta90$Concentration),
        #                    labels = round(unique(testDF$pta90$Concentration), 2)
        # )+
        scale_color_discrete(name = "Threshold", labels = c("50% fT ≥ EC90", "70% fT ≥ EC90", "90% fT ≥ EC90")) +
        theme(axis.title.x = element_text(face = 'bold', size = 15),
              axis.title.y = element_text(face = 'bold', size = 15),
              axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
              axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
              strip.text.x = element_text(face = 'bold', size = 10))
      return(pd)
    })
  })
  
  observeEvent(input$submitPara,{
    updateTabsetPanel(
      session = session,
      inputId = "displayMain",
      selected = "Summary Board"
    )
    
    if(!(any(is.numeric(c(input$vdss,input$cl,input$ec50))))||any(is.na(c(input$vdss,input$cl,input$ec50)))){
      
      showNotification("Error: Volume of Distribution, Clearance or EC50 is missing.", duration = 15, type = "error", session = session)
      
      showModal(shiny::modalDialog(title = "Error:",h6("Volume of Distribution, Clearance or EC50 needs to be provided."),easyClose = TRUE, size = "l"))
      #Stop the confirmation
      return()
    }
    
    testDF <- pkpdSimulation(input,output,controlFlow)
    controlFlow$simulate <- testDF
    output$PK <- renderPlot({
      tu <- 1
      cu <- 1
      pk <- ggplot(data=testDF$concentration_qt,aes(x=Time))+
        # facet_wrap(~site, nrow = 2)+
        geom_line(aes(y=qt_50/cu), color = "#f46e32",linetype=1, size=1)+
        geom_text(aes(x=max(testDF$concentration_qt$Time), y=testDF$ec50, label = "EC50"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
        geom_text(aes(x=max(testDF$concentration_qt$Time), y=testDF$ec90, label = "EC90"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
        annotate("segment", x=0, xend=max(testDF$concentration_qt$Time), y=testDF$ec50, yend=testDF$ec50, linetype="dotted", size=1)+
        annotate("segment", x=0, xend=max(testDF$concentration_qt$Time), y=testDF$ec90, yend=testDF$ec90, linetype="dashed", size=1)+
        geom_ribbon(aes(ymin=qt_025/cu, ymax=qt_975/cu), fill = "#f46e32", alpha = 0.2)+
        scale_y_log10()+
        xlab("Time (Hour)")+
        # ylab("Concentration (ug/ml)")+
        ylab("Concentration (mg/L)")+
        theme_bw()+
        theme(legend.position = "none")+
        theme(axis.title.x = element_text(face = 'bold', size = 15),
              axis.title.y = element_text(face = 'bold', size = 15),
              axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
              axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
              strip.text.x = element_text(face = 'bold', size = 10))
      
      return(pk)
    })
    
    output$PD <- renderPlot({
      tu <- 1
      cu <- 1
      pd <- ggplot(data=testDF$pta90,aes(x=Concentration))+
        # facet_wrap(~site, nrow = 2)+
        geom_line(aes(y=PTA, group = Threshold, color = Threshold), linetype=1, size=1)+
        geom_point(aes(y=PTA,group = Threshold, color = Threshold), size=2)+
        # geom_ribbon(aes(ymin=qt_025/cu, ymax=qt_975/cu), fill = "#2CA02C", alpha = 0.2)+
        xlab("EC90 (mg/L)")+
        ylab("PTA (%)")+
        theme_bw()+
        theme(
          # legend.position = c(.1, .1),
          legend.justification = c("left", "bottom")
          # legend.box.just = "right",
          # legend.margin = margin(6, 6, 6, 6)
        )+
        theme(legend.text=element_text(size=11))+
        guides(color = guide_legend(title = "Efficacy threshold"))+
        # scale_x_continuous("EC90 (mg)", breaks = unique(testDF$pta90$Concentration),
        #                  labels = round(unique(testDF$pta90$Concentration), 2)
        #                  )+
        scale_color_discrete(name = "Threshold", labels = c("50% fT ≥ EC90", "70% fT ≥ EC90", "90% fT ≥ EC90")) +
        theme(axis.title.x = element_text(face = 'bold', size = 15),
              axis.title.y = element_text(face = 'bold', size = 15),
              axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
              axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
              strip.text.x = element_text(face = 'bold', size = 10))
      return(pd)
    })
    
    output$PTASteady <- renderPlot({
      tu <- 1
      cu <- 1
      pd <- ggplot(data=testDF$pta90Steady,aes(x=Concentration))+
        # facet_wrap(~site, nrow = 2)+
        geom_line(aes(y=PTA, group = Threshold, color = Threshold), linetype=1, size=1)+
        geom_point(aes(y=PTA,group = Threshold, color = Threshold), size=2)+
        # geom_ribbon(aes(ymin=qt_025/cu, ymax=qt_975/cu), fill = "#2CA02C", alpha = 0.2)+
        xlab("EC90 (mg/L)")+
        ylab("PTA (%)")+
        theme_bw()+
        theme(
          # legend.position = c(.1, .1),
          legend.justification = c("left", "bottom")
          # legend.box.just = "right",
          # legend.margin = margin(6, 6, 6, 6)
        )+
        # annotate("rect", xmin = controlFlow$ec50$from, xmax = controlFlow$ec50$to, ymin = -Inf, ymax = Inf, alpha = 0.2)+
        theme(legend.text=element_text(size=11))+
        guides(color = guide_legend(title = "Efficacy threshold"))+
        # scale_x_continuous("EC90 (mg)", breaks = unique(testDF$pta90$Concentration),
        #                    labels = round(unique(testDF$pta90$Concentration), 2)
        # )+
        scale_color_discrete(name = "Threshold", labels = c("50% fT ≥ EC90", "70% fT ≥ EC90", "90% fT ≥ EC90")) +
        theme(axis.title.x = element_text(face = 'bold', size = 15),
              axis.title.y = element_text(face = 'bold', size = 15),
              axis.text.x = element_text(face = 'bold', size = 10, color = 'black'),
              axis.text.y = element_text(face = 'bold', size = 10, color = 'black'),
              strip.text.x = element_text(face = 'bold', size = 10))
      return(pd)
    })
    
    # addClass("PD", "grayBox")
    # addClass("PTASteady", "grayBox")
  })
  
  observeEvent(input$modelSelection, {
    modName <- paste0("./mod_", input$modelSelection,".R")
    print(modName)
    if(modName!="./mod_.R"){
      source(modName)
    }

    if(exists("mod_params")){
      print("Here")
      # updateSelectizeInput(inputId = 'drugNameInput', session = session,selected = drug)
      # updateNumericInput(session, inputId = "FBio",value = as.numeric(mod_params$theta[["tv.ka"]])) # [1] is the oral absorption
      updateNumericInput(session, inputId = "cl",value = as.numeric(mod_params$theta[["tv.CL"]])) #clearance
      updateNumericInput(session, inputId = "vdss",value = as.numeric(mod_params$theta[["tv.Vc"]])) #volume of distribution
    }
    
    if(input$modelSelection == ""){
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
          output$vdPlot <- renderPlot({
            vdNo = c(1:nrow(pkParameter))
            ggplot(data=pkParameter, aes(x=vdNo, y=volume_of_distribution)) +
              geom_bar(stat="identity",
                       width=0.8,
                       fill = "#7D8BE0")+
              xlab("Number")+
              ylab("Volume of Distribution (L)")
          })
        }
        controlFlow$cl <- NA
        if(nrow(pkParameter)!=0){
          controlFlow$cl <- pkParameter$clearance[1] *60/1000
          # controlFlow$omega[2] <- var(log(pkParameter$clearance *60/1000 ))
          output$clPlot <- renderPlot({
            vdNo = c(1:nrow(pkParameter))
            ggplot(data=pkParameter, aes(x=vdNo, y=clearance)) +
              geom_bar(stat="identity",
                       width=0.8,
                       fill = "#7D8BE0")+
              xlab("Number")+
              ylab("Clearance (L/Hour)")
          })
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
          
          ecParameter$value <- as.numeric(ecParameter$standard_value)*drugTable$full_MW[1]/1e3/1e3
          print(ecParameter)
          tempRange <- ecParameter %>% group_by(Virus) %>% group_split
          tempStart <- c()
          tempEnd <- c()
          tempVirus <- c()
          for(z in 1:length(tempRange)){
            #change ec50 to ec90
            tempStart <- append(tempStart, min(tempRange[[z]]$value)*9)
            tempEnd <- append(tempEnd, max(tempRange[[z]]$value)*9)
            tempVirus <- append(tempVirus, unique(tempRange[[z]]$Virus))
          }
          
          dataRanges <- data.frame(
            from=tempStart,
            to=tempEnd,
            Virus = tempVirus
          )
          controlFlow$ec50 <- dataRanges
          
          output$ecPlot <- renderPlot({
            vdNo = c(1:nrow(ecParameter))
            ggplot(data=ecParameter, aes(x=vdNo, y=value, fill = Virus)) +
              geom_bar(stat="identity",
                       width=0.9)+
              xlab("Number")+
              ylab("EC50/IC50 (mg)")
          })
        }
        updateNumericInput(inputId = 'ec50', session = session,value = choiceList)
        
      }
    }
  })
  
  observeEvent(input$logControl,{
    if(length(controlFlow$simulate)<=3){
      return()
    }else{
      testDF <- controlFlow$simulate
      output$PK <- renderPlot({
        tu <- 1
        cu <- 1
        pk <- ggplot(data=testDF$concentration_qt,aes(x=Time))+
          # facet_wrap(~site, nrow = 2)+
          geom_line(aes(y=qt_50/cu), color = "#f46e32",linetype=1, size=1)+
          geom_text(aes(x=max(testDF$concentration_qt$Time), y=testDF$ec50, label = "EC50"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
          geom_text(aes(x=max(testDF$concentration_qt$Time), y=testDF$ec90, label = "EC90"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
          annotate("segment", x=0, xend=max(testDF$concentration_qt$Time), y=testDF$ec50, yend=testDF$ec50, linetype="dotted", size=1)+
          annotate("segment", x=0, xend=max(testDF$concentration_qt$Time), y=testDF$ec90, yend=testDF$ec90, linetype="dashed", size=1)+
          geom_ribbon(aes(ymin=qt_025/cu, ymax=qt_975/cu), fill = "#f46e32", alpha = 0.2)+
          xlab("Time (Hour)")+
          # ylab("Concentration (ug/ml)")+
          ylab("Concentration (mg/L)")+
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