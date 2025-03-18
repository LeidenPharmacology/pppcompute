library(bs4Dash)
library(htmltools)
library(DT)
library(fresh)
library(shiny)
library(shinyWidgets)
library(shinyjs)
library(RSQLite)
library(readxl)
library(shinyhelper)
library(ggplot2)
library(dplyr)
library(rxode2)
library(units)
library(DBI)
library(measurements)
library(purrr)
library(readr)
library(rhandsontable)
library(cowplot)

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
  "  '<strong>PPP-COMPUTE</strong> demo';",
  "})",
  ".observe(element, {",
  "  attributes: true ",
  "});",
  "});"
)
jsColour <- "
      $(document).on('shiny:inputchanged', function(event) {
        if (event.target.type === 'number') {
          checkNumericInputs();
        }
      });

      function checkNumericInputs() {
        document.querySelectorAll('.shiny-bound-input[type=\"number\"]').forEach(function(input) {
          if (input.value === '') {
            input.style.backgroundColor = '#ffcccc';  // Light red
          } else {
            input.style.backgroundColor = '';
          }
        });
      }

      $(document).ready(function() {
        checkNumericInputs();
      });
    "

ui <- dashboardPage(
  title = "PPP Platform Demo",
  help = NULL, dark = NULL, #cancel the help and dark switch
  header = dashboardHeader(
    title = dashboardBrand(
      title = "test",color = 'navy'
    )
  ),
  # sidebar = customSideBar,
  sidebar = dashboardSidebar(
    skin = "light",
    disable = FALSE,
    status = "navy",
    minified = FALSE,
    # fixed = FALSE,
    tags$head(tags$style(HTML(css)),
              tags$script(HTML(js))),
    # tags$style(paste0(".shiny-input-number.form-control.shiny-bound-input {background-color: ", "#fa6", " !important;})")),
    tags$head(
      tags$script(HTML(jsColour))
    ),
    tags$head(tags$style(".rightAlign{float:right;}")),
    tags$head(
      tags$style(HTML(".selectize-control {position: static;}"))
    ),
    fluidRow(
      column(width = 6, offset = 6,
             actionButton(inputId = "submitPara", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
                          style="color: #fff; background-color: #001158; border-color: #001158"
                          , class = 'rightAlign')
      )
    ),
    
    
    accordion(
      id = "parameterDrugSim",
      accordionItem(
        title = "Virus Selection",
        status = "navy",
        collapsed = FALSE,
        selectizeInput(inputId = 'virusFamilyInput',
                       # width = 400,
                       multiple = FALSE,
                       label = 'Virus Family',
                       # choices = df.virus$Virus
                       choices = c()
        ),
        selectizeInput(inputId = 'virusInput',
                       multiple = FALSE,
                       label = 'Virus Name',
                       choices = c('')
        ),
        tags$style(type='text/css', 
                     ".selectize-dropdown-content {
                                       max-height: 110px; ## CHANGE THIS
                                       }"
        )
        ,br()
        ,br()
        ,br()
        ,br()
      ),
      
      accordionItem(
        title = "Drug and Pharmacokinetic Parameters",
        status = "navy",
        collapsed = TRUE,
        
        selectizeInput(inputId = 'drugNameInput',
                       label = 'Drug Selection',
                       choices = c("")),
        
        fluidRow(
          column(width = 11, #offset = 3,
                 prettySwitch("modelSwitch",label = "Using Model Library",value = FALSE,status = "primary",fill = TRUE)
          )
        ),
        conditionalPanel("input.modelSwitch == true", uiOutput("modelSelectPanel")),
        fluidRow(
          column(6,
                 numericInput("FBio", HTML(paste("Bioavailability (%): <br/><br/>")), 100, min = 0, max = 100)
                 ,numericInput("cl", HTML("Clearance (L/h): <br/><br/>"), 13, min = 1e-10, max = 1100)
                 ,numericInput("proteinBinding", "Protein Binding (%):", 0, min = 0, max = 100)
          ),
          column(6,
                 numericInput("ka", "Absorption Rate constant (/h):", 0.5, min = 0, max = 1)
                 # ,tags$style(paste0("#", ("vdss"), "{background-color: ", "#F8D06B", " !important;})"))
                 ,numericInput("vdss", "Volume of Distributions (L):", 0.84, min = 1e-10, max = 200)
                 ,conditionalPanel("input.modelSwitch == true", uiOutput("pkModelDetail"))
          )
        )
        # ,hr()
        
      ),
      accordionItem(
        title = "Pharmacodynamic Parameters",
        status = "navy",
        collapsed = TRUE,
        fluidRow(
          column(12,
                 selectInput("pdSelect", "PD Model", choices = c("Empirical", "Mechanistic"), selected = "Empirical")
          )
        ),
        conditionalPanel("input.pdSelect == 'Empirical'", uiOutput("pdTargetPanelEmpirical"))
        ,conditionalPanel("input.pdSelect == 'Mechanistic'", uiOutput("pdTargetPanelMechanistic"))
        ,br()
        ,br()
        ,br()
      ),
      accordionItem(
        title = "Dosing Regimen",
        status = "navy",
        collapsed = TRUE,
        fluidRow(
          column(width = 8, offset = 4,
                 actionButton(inputId = "removeDosingRegimen", label = "Remove", icon = tags$i(class = "fa-solid fa-minus"),
                              style="color: #fff; background-color: #001158; border-color: #001158"
                              , class = 'rightAlign')
                 ,actionButton(inputId = "addDosingRegimen", label = "Add", icon = tags$i(class = "fa-solid fa-plus"),
                              style="color: #fff; background-color: #001158; border-color: #001158"
                              , class = 'rightAlign')
          )
        ),
        tabsetPanel(
          id = "dosePanel",
          # type = "pills",
          tabPanel("Plan 1",
                   fluidRow(
                     column(6,
                            numericInput("init1_1_1", "Loading Dose (mg/kg):", value = 5, min = 0, max = 30, step = 1),
                            numericInput("D1_1","Duration (day):",min = 1, max = 6, value = 6,step = 1)
                     ),
                     column(6,
                            numericInput("amt1_1_1","Maintenance Dose (mg/kg):", min = 0, max = 30, value = 5, step = 1),
                            numericInput("ii1_1","Dosing Interval (h):",min = 1, max = 24,value=24, step=1)
                     )
                   )
                   )
        )
      ),
      accordionItem(
        title = "Patient Settings",
        status = "navy",
        collapsed = TRUE,
        numericInput("bw", "Body weight (kg):", 70, min = 1, max = 200)
      )
      
    ), #end of the first accordion
    ,expandOnHover = TRUE
    ,collapsed = FALSE
  ),
  footer = bs4DashFooter(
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
        sidebar_width = "450px"
      )
    )),
    
    tabsetPanel(id = "displayMain",
                tabPanel(title = "Summary",
                         br(),
                         # uiOutput("summaryDisplay"),
                         fluidRow(
                           box(width = 12,status = "navy", solidHeader = TRUE,collapsible = FALSE,
                               fluidRow(
                                 column(7,
                                        shinycssloaders::withSpinner(
                                          plotOutput("summaryPlot", height = "400px")
                                        )),
                                 column(5,
                                        uiOutput("summaryPlan")
                                 )
                               )
                               
                           )
                         )
                         
                ),
                tabPanel(title = "Plan 1",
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
                                          
                                          plotOutput(paste0("PK1"),height="280px")
                                        )
                                 ),
                                 column(4,
                                        bs4ValueBoxOutput(paste0("rltSummary1"), width = 12)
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
                                          plotOutput("PTASteady1", height="350px")
                                        )
                                        # ,plotOutput("ecHist1",height="100px")
                                 ),
                                 column(4,
                                        # h6("Table: Minimum/Maximum PTA corresponding to observed EC90 values"),
                                        uiOutput("minMaxPTATableTitle1"),
                                        # Here is the general title for adding the free/total drug title 
                                        # conditionalPanel("input.proteinBinding == NA", uiOutput("ptaPlotNote")),
                                        # h6(paste("PTA based on the free drug plasma concentration")),
                                        shinycssloaders::withSpinner(
                                          rHandsontableOutput("minMaxPTATable1")
                                        )
                                 )
                               )
                           )
                         )
                )
    )
    
  )#dashboardBody
)#ui
