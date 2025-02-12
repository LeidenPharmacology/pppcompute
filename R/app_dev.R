library(bs4Dash)
library(DT)
library(fresh)
library(shiny)
library(shinyWidgets)
library(RSQLite)
library(readxl)
library(shinyhelper)
library(ggplot2)
library(dplyr)
library(rxode2)
library(DBI)
library(measurements)

# source("staticInfo.R")
source("rxode_module.R")

css <- c(
  ".sidebar-mini.sidebar-collapse .brand-text {",
  "  all: unset;",
  "}",
  "[class*='sidebar-light'] .brand-link {",
  "  text-align: center;",
  "}",
  ".main-footer {
            background-color: #001158;
            color: #001158;
          }",
  ".main-footer a {
            color: #001158;
          }",
  ".grayBox {border: 2px solid gray;}"
)

js <- c(
  "document.addEventListener('DOMContentLoaded', function(event) {",
  "var element = document.querySelector('body');",
  "new MutationObserver((mutations) => {",
  "document.querySelector('.brand-text').innerHTML = ",
  "  (mutations[0].target.classList.contains('sidebar-collapse')) ?",
  "  '<strong>PPP</strong>' :",
  "  '<strong>PPP</strong> platform demo';",
  "})",
  ".observe(element, {",
  "  attributes: true ",
  "});",
  "});"
)

ui <- dashboardPage(
  title = "PPP Platform Demo",
  header = dashboardHeader(
    title = dashboardBrand(
      title = "test",color = 'navy'
    )
  ),
  
  sidebar = dashboardSidebar(
    skin = "light",
    status = "navy",
    tags$head(tags$style(HTML(css)),
              tags$script(HTML(js))),
    tags$style(HTML(".js-irs-0 .irs-single, .js-irs-0 .irs-bar-edge, .js-irs-0 .irs-bar {background: #001158}")),
    tags$style(HTML(".js-irs-1 .irs-single, .js-irs-0 .irs-bar-edge, .js-irs-1 .irs-bar {background: #001158}")),
    tags$style(HTML(".js-irs-2 .irs-single, .js-irs-0 .irs-bar-edge, .js-irs-2 .irs-bar {background: #001158}")),
    tags$style(HTML(".js-irs-3 .irs-single, .js-irs-0 .irs-bar-edge, .js-irs-3 .irs-bar {background: #001158}")),
    tags$head(tags$style(".rightAlign{float:right;}")),
    
    bs4SidebarMenu(
      id = "parameterSelectionTabSet",
      compact = TRUE,
      bs4SidebarMenuItem(
        startExpanded = FALSE,
        icon = icon("square-virus", class = "far-3x"),
        text = "Target/Drug Selection"
        ,box(
          width = 12,id = 'sidebox1',
          # status = "transparent",
          solidHeader = FALSE,
          collapsible = FALSE,
          # selectizeInput(inputId = 'virusGroupInput',
          #                # width = 400,
          #                multiple = FALSE,
          #                label = 'Virus Group',
          #                # choices = df.virus$Virus
          #                choices = c()
          # ),
          selectizeInput(inputId = 'virusFamilyInput',
                         # width = 400,
                         multiple = FALSE,
                         label = 'Virus Family',
                         # choices = df.virus$Virus
                         choices = c()
          ),
          
          selectizeInput(inputId = 'virusInput',
                         # width = 400,
                         multiple = FALSE,
                         label = 'Virus Name',
                         # choices = df.virus$Virus
                         choices = c('SARS-CoV-2', 'HIV')
          ),
          # selectizeInput(inputId = 'paraInputTerm1',
          #             # width = 400,
          #             label = 'Drug Development Phase',
          #             # choices = c("Approved", "Phase III", "Phase II","Phase I", "Pre-clinical"),
          #             choices = drugPhaseList,
          #             selected = "Approved"),
          pickerInput(inputId = 'drugNameInput',
                      # width = 400,
                      label = 'Drug Selection',
                      choices = c(""))
          
          ,actionButton(inputId = "submitPara", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
                        style="color: #fff; background-color: #001158; border-color: #001158"
                        , class = 'rightAlign')
          
          
        )
      )#bs4SidebarMenuItem
      
      ,bs4SidebarMenuItem(
        startExpanded = FALSE,
        icon = icon("hourglass-half", class = "far-3x"),
        text = "Dosing Regimen"
        ,box(
          width = 12,id = 'sidebox_dosing',
          # status = "navy",
          solidHeader = FALSE,
          collapsible = FALSE,
          sliderInput("init1_1_1","Loading Dose (mg/kg):", min = 0, max = 30, value = 5, step = 1),
          sliderInput("amt1_1_1","Maintenance Dose (mg/kg):", min = 0, max = 30, value = 5, step = 1),
          # sliderInput("amt1_2_1","Amount (mg):", min = 0, max = 800, value = 300, step = 50),
          sliderInput("D1_1","Duration (day):",min = 1, max = 6, value = 6,step = 1),
          sliderTextInput("ii1_1","Dosing Interval (h):",choices = c(3,6,8,12,24),selected=24,grid = TRUE)
        )
        # ,tags$script(HTML("$('.box').eq(0).css('border', '5px solid #3DA0D1');"))
      )#bs4SidebarMenuItem
      
      ,bs4SidebarMenuItem(
        startExpanded = FALSE,
        icon = icon("prescription-bottle-medical", class = "far-3x"),
        text = "PK/PD Parameters"
        ,box(
          width = 12,id = 'sidebox3',
          # status = "transparent",
          solidHeader = FALSE,
          collapsible = FALSE,
          numericInput("FBio", "Bioavailability (%):", 100, min = 0, max = 100)
          ,numericInput("cl", "Clearance (L/Hour):", 13, min = 1e-10, max = 1100)
          ,numericInput("vdss", "Volume of Distributions (L):", 0.84, min = 1e-10, max = 200)
          
          ,numericInput("proteinBinding", "Protein Binding (%):", 0, min = 0, max = 100)
          # ,hr(),# separate
          ,numericInput(inputId = "emax", "Emax (%)", 100, min = 0, max = 100)
          ,numericInput(inputId = 'ec50',
                        label = 'EC50/IC50 (nM)',value =50000)
          
        )
      )#bs4SidebarMenuItem
      
      ,bs4SidebarMenuItem(
        startExpanded = FALSE,
        icon = icon("circle-user", class = "far-3x"),
        text = "Patient Settings"
        ,box(
          width = 12,id = 'sidebox2',
          # status = "navy",
          solidHeader = FALSE,
          collapsible = FALSE,
          numericInput("bw", "Body weight (kg):", 70, min = 1, max = 200),
          selectizeInput(inputId = 'modelSelection',
                         # width = 400,
                         multiple = FALSE,
                         label = 'Model Selection',
                         # choices = df.virus$Virus
                         choices = c("Select" = "",'Abacavir-Fauchet 2014-Pregnant Women' = "Abacavir_Fauchet_2014")
          )
        )
      )#bs4SidebarMenuItem
      
      # ,bs4SidebarMenuItem(
      #   startExpanded = FALSE,
      #   icon = icon("circle-user", class = "far-3x"),
      #   text = "Model Library"
      #   ,box(
      #     width = 12,id = 'sidebox2',
      #     # status = "navy",
      #     solidHeader = FALSE,
      #     collapsible = FALSE,
      #     
      #     # switchInput("logswitch", "Results in log-scale",value = TRUE)
      #   )
      # )#bs4SidebarMenuItem
      
      # ,switchInput("logswitch", "Results in log-scale",value = TRUE,inline = TRUE, width = "100%")
    )#bs4SidebarMenu
    
    ,expandOnHover = TRUE
    ,collapsed = TRUE
  ),
  # controlbar = bs4DashControlbar(
  #   skin = "light",width = "500px",pinned = FALSE,
  #   # br(),br(),
  #   box(title = "Patient Information",
  #       width = 12,
  #       status = "navy",
  #       id = 'sidebox2',
  #       solidHeader = FALSE,
  #       collapsible = TRUE,
  #       numericInput("bw", "Body weight (kg):", 70, min = 1, max = 200)
  #   )
  #   # ,box(
  #   #   width = 12,id = 'sidebox_dosing',
  #   #   title = "Dosing Regimen",status = "navy",
  #   #   solidHeader = FALSE,
  #   #   collapsible = TRUE,
  #   #   sliderInput("amt1_1_1","Dose Amount (mg/kg):", min = 0, max = 20, value = 5, step = 1),
  #   #   # sliderInput("amt1_2_1","Amount (mg):", min = 0, max = 800, value = 300, step = 50),
  #   #   sliderInput("D2_1","Duration (day):",min = 0, max = 6, value = 6,step = 1),
  #   #   sliderTextInput("ii2_1","Dosing Interval (h):",choices = c(3,6,8,12,24),selected=24,grid = TRUE)
  #   # )
  #   ,box(
  #     width = 12,id = 'sidebox3',status = "navy",
  #     title = "PK/PD Parameters",
  #     solidHeader = FALSE,
  #     collapsible = TRUE,
  #     numericInput("vdss", "Volume of Distributions (L):", 0.84, min = 1e-10, max = 200)
  #     ,numericInput("cl", "Clearance (L/Hour/kg):", 13, min = 1e-10, max = 1100)
  #     ,numericInput(inputId = "emax", "Emax (%)", 100, min = 0, max = 100)
  #     ,numericInput(inputId = 'ec50',
  #                   label = 'EC50/IC50 (nM)',
  #                   (50000), min = 0)
  #
  #   )
  #   ,actionButton(inputId = "submitPara", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
  #                 style="color: #fff; background-color: #001158; border-color: #001158"
  #                 , class = 'rightAlign')
  # ),
  footer = bs4DashFooter(
    # left = a(
    #   href = "https://twitter.com/divadnojnarg",
    #   target = "_blank", "@DivadNojnarg",
    # ),
    left = span(tagList(
      tags$img(src = "LU_logo.png", width = "80px")
      ,tags$img(src = "LACDR_logo.png", width = "80px")
    )),
    right = "2025",
    fixed = TRUE
  ),
  body = dashboardBody(
    
    use_theme(create_theme(
      bs4dash_layout(
        sidebar_width = "400px"
      )
    )),
    
    tabsetPanel(id = "displayMain",
                tabPanel(title = "Summary Board",
                         br(),
                         fluidRow(
                           box(width = 6,collapsible = FALSE,title = "Pharmacokinetics",
                               status = "navy",
                               # tags$h5("Pharmacokinetics"),
                               solidHeader = TRUE,
                               # br(),
                               materialSwitch(inputId = "logControl", label = "Log10",inline = TRUE, value = TRUE,
                                              status = "default"),
                               shinycssloaders::withSpinner(
                                 
                                 plotOutput("PK",height="400px")
                               )
                           ),
                           box(width = 6,collapsible = FALSE,title = "Probability of Target Attainment",
                               # tags$h5("Pharmacodynamics"),
                               status = "olive",
                               solidHeader = TRUE,
                               # br(),
                               shinycssloaders::withSpinner(
                                 plotOutput("PD"
                                            # ,height="400px"
                                            )
                               ),
                               hr(),
                               shinycssloaders::withSpinner(
                                 plotOutput("PTASteady"
                                            # ,height="400px"
                                            )
                               )
                           )
                         ),
                         fluidRow(
                           box(width = 4,collapsible = FALSE, title = "Volume of Distribution",
                               status = "navy",
                               solidHeader = TRUE,
                               shinycssloaders::withSpinner(
                                 plotOutput("vdPlot", height = "200px", click = "plot_click_vd")
                               )),
                           box(width = 4,collapsible = FALSE, title = "Clearance",
                               status = "navy",
                               solidHeader = TRUE,
                               shinycssloaders::withSpinner(
                                 plotOutput("clPlot", height = "200px", click = "plot_click_cl")
                               )),
                           box(width = 4,collapsible = FALSE, title = "EC50/IC50",
                               status = "orange",
                               solidHeader = TRUE,
                               shinycssloaders::withSpinner(
                                 plotOutput("ecPlot", height = "200px", click = "plot_click_ab")
                               ))
                         )
                ),
                # tabPanel(title = "Pharmacokinetics"),
                # tabPanel(title = "Pharmacodynamic"),
                tabPanel(title = "Drug Information",
                         # title = uiOutput("mainDisplay1"),
                         value = "drugDataPanel",
                         br(),
                         # actionButton(inputId = "submitPara", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
                         #                    style="color: #fff; background-color: #001158; border-color: #001158"),
                         fluidRow(style = "font-size: 75%",
                                  box(width = 12,
                                      collapsible = TRUE,status = "navy",
                                      solidHeader = TRUE,
                                      title = "Drug Candidates",
                                      shinycssloaders::withSpinner(DT::DTOutput("drugCandidateTable"))
                                  )),
                         fluidRow(style = "font-size: 75%",
                                  box(width = 12,
                                      collapsible = TRUE,status = "olive",
                                      solidHeader = TRUE,
                                      title = "PK Parameters",
                                      shinycssloaders::withSpinner(DT::DTOutput("drugPKTable"))
                                  )
                                  ,
                                  box(width = 12,
                                      collapsible = TRUE,status = "orange",
                                      solidHeader = TRUE,
                                      title = "EC50/IC50",
                                      shinycssloaders::withSpinner(DT::DTOutput("drugICTable"))
                                  )
                         )#end of fluidRow
                         
                ),
                selected = "Summary Board"
    )
    
  )#dashboardBody
)#ui

# Define server logic required to draw a histogram
server <- function(input, output, session) {
  controlFlow <- reactiveValues()
  controlFlow$queryTable <- reactiveValues()
  controlFlow$pkTable <- reactiveValues()# this is new for getting pk value
  controlFlow$icTable <- reactiveValues()# this is new for getting ic50/ec50 values
  controlFlow$displayTable <- reactiveValues()
  controlFlow$vdss <- reactiveValues()
  controlFlow$cl <- reactiveValues()
  controlFlow$virusList <- reactiveValues()
  controlFlow$omega <- c(0.2^2, 0.2^2) #c("est.vd", "est.cl")
  controlFlow$simulate <- reactiveValues()
  message.id <- NULL
  
  #locally load the connection of the database
  pppDB <- dbConnect(RSQLite::SQLite(), paste0(dirname(getwd()),"/Data/PPP_db.sqlite"))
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
      a <- controlFlow$displayTable[controlFlow$displayTable$Name==input$drugNameInput,]
      print(a)
      #       ec50List <- dbGetQuery(pppDB, paste("SELECT
      #       bio.chembl_id,
      #       bio.standard_type AS Type,
      #       bio.standard_value AS Value,
      #       bio.standard_units AS Units,
      #       bio.Virus AS Virus
      # FROM
      #     Bioassay_Virus_Drug bio
      # WHERE
      #     bio.chembl_id LIKE '%", a$chembl_id,"%'
      #     OR bio.Name LIKE '%", a$Name,"%';"))
      #       print(head(ec50List))
      b <- controlFlow$pkTable[controlFlow$pkTable$Name==input$drugNameInput,]
      print(b)
      c <- controlFlow$icTable[controlFlow$icTable$Name==input$drugNameInput,]
      
      controlFlow$vdss <- NA
      if(nrow(b)!=0){
        controlFlow$vdss <- b$volume_of_distribution[1]
        controlFlow$omega[1] <- var(log(b$volume_of_distribution))
        output$vdPlot <- renderPlot({
          vdNo = c(1:nrow(b))
          ggplot(data=b, aes(x=vdNo, y=volume_of_distribution)) +
            geom_bar(stat="identity",
                     width=0.8,
                     fill = "#7D8BE0")+
            xlab("Number")+
            # ylab("Concentration (ug/ml)")+
            ylab("Volume of Distribution (L)")
        })
      }
      controlFlow$cl <- NA
      if(nrow(b)!=0){
        controlFlow$cl <- b$clearance[1] *60/1000
        # controlFlow$omega[2] <- var(log(b$clearance *60/1000 ))
        output$clPlot <- renderPlot({
          vdNo = c(1:nrow(b))
          ggplot(data=b, aes(x=vdNo, y=clearance)) +
            geom_bar(stat="identity",
                     width=0.8,
                     fill = "#7D8BE0")+
            xlab("Number")+
            # ylab("Concentration (ug/ml)")+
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
      c <- c[((c$standard_type=='EC50'|c$standard_type=='IC50') & c$Name==input$drugNameInput),]
      print(c)
      if(nrow(c)!=0){
        choiceList <- c$standard_value[1]
        output$ecPlot <- renderPlot({
          vdNo = c(1:nrow(c))
          ggplot(data=c, aes(x=vdNo, y=log(standard_value, base = 10), fill = Virus)) +
            geom_bar(stat="identity",
                     width=0.9)+
            xlab("Number")+
            # ylab("Concentration (ug/ml)")+
            ylab("log10(EC50/IC50) (nMol)")
        })
      }
      
      # updatePickerInput(inputId = 'ec50', session = session,
      #                   # selected = choiceList,
      #                   choices = unique(choiceList))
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
    updatePickerInput(inputId = 'drugNameInput', session = session,choices = sort(unique(controlFlow$displayTable$Name)))
    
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
        xlab("EC90 (mg)")+
        ylab("PTA (%)")+
        theme_bw()+
        theme(
          # legend.position = c(.1, .1),
          legend.justification = c("left", "bottom")
          # legend.box.just = "right",
          # legend.margin = margin(6, 6, 6, 6)
        )+
        theme(legend.text=element_text(size=11))+
        scale_x_continuous("EC90 (mg)", breaks = unique(testDF$pta90$Concentration),
                         labels = round(unique(testDF$pta90$Concentration), 2)
                         )+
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
        xlab("EC90 (mg)")+
        ylab("PTA (%)")+
        theme_bw()+
        theme(
          # legend.position = c(.1, .1),
          legend.justification = c("left", "bottom")
          # legend.box.just = "right",
          # legend.margin = margin(6, 6, 6, 6)
        )+
        theme(legend.text=element_text(size=11))+
        scale_x_continuous("EC90 (mg)", breaks = unique(testDF$pta90$Concentration),
                           labels = round(unique(testDF$pta90$Concentration), 2)
        )+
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

# Run the application
shinyApp(ui = ui, server = server)
