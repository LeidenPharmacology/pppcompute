library(bs4Dash)
library(htmltools)
library(DT)
library(effsize)
library(fresh)
library(shiny)
library(shinybusy)
library(shinyWidgets)
library(shinyjs)
library(RSQLite)
library(readxl)
library(shinyhelper)
library(stringr)
library(ggplot2)
library(dplyr)
library(rxode2)
library(units)
library(DBI)
library(measurements)
library(purrr)
library(readr)
library(reticulate)
library(rhandsontable)
library(cowplot)
library(pracma)
library(openxlsx)


# Extra files for the 
# if(!interactive()){
  source("clinical_trial.R")
  source("viral_dynamics.R")
  source("rxode_module.R")
  source("saveSimulation.R")
  source("util.R")
# }

# 06-27: Maybe to retire code for the header modification when half-fold or fully open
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
  ".grayBox {border: 2px solid gray;}",
  ".content {
    overflow-y: auto;
  }"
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
#Here is to change the appearance of empty UI to light red 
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

#The beginning of the UI page, with a dashboardPage
ui <- dashboardPage(
  
  # The setting of the header on the top of sidebar
  # Right now it shows the "PPP Platform Demo"
  title = "PPP Platform Demo",
  help = NULL,
  dark = NULL, #cancel the help and dark switch
  header = dashboardHeader(
    title = dashboardBrand(
      title = "test",color = 'navy'
    )
  ),
  # sidebar UI with the User selection on the drug simulation and the clinical trial design
  sidebar = dashboardSidebar(
    skin = "light",
    disable = FALSE,
    status = "navy",
    minified = FALSE,
    
    useShinyjs(),
    # 06-27: maybe retire code for the sidebar header change 
    tags$head(tags$style(HTML(css)),
              tags$script(HTML(js))),
    # Using the predefined css and js file to highlight the unfilled parameter with light red
    tags$head(
      tags$script(HTML(jsColour))
    ),
    # Predefined the height of the select UI and the word location of all UI
    tags$head(tags$style(".rightAlign{float:right;}")),
    tags$head(
      tags$style(HTML(".selectize-control {position: static;}"))
    ),
    # control the drop-down menu height
    tags$style(type='text/css', 
               ".selectize-dropdown-content {
                                       max-height: 150px; ## CHANGE THIS
                                       }"
    ),
    
    # Start of the tabset in switching drug repurposing and clinical trial design
    tabsetPanel(id = "switchSimCT",
                # Start of the drug repurposing with PKPD simulation
                tabPanel(title = "PK/PD Simulation",
                         # Defined button of simulation floating on top of the resting accordion folder
                         # This button is used to submit the parameters for PKPD simulation
                         fluidRow(
                           # column(width = 5, #offset = 1,
                           #        actionButton(inputId = "savePara", label = "Save", icon = tags$i(class = "fa-solid fa-gear"),
                           #                     style="color: #fff; background-color: #001158; border-color: #001158"
                           #                     , class = 'rightAlign')
                           # ),
                           column(width = 12, #offset = 6,
                                  # actionButton(inputId = "savePara", label = "Save", icon = tags$i(class = "fa-solid fa-floppy-disk"),
                                  #              style="color: #fff; background-color: #001158; border-color: #001158"
                                  #              , class = 'rightAlign', width = '120px'),
                                  actionButton(inputId = "submitPara", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
                                               style="color: #fff; background-color: #001158; border-color: #001158"
                                               , class = 'rightAlign', width = '120px')
                           )
                         ),
                         # Define the first section of the viral family/virus selection
                         accordion(
                           id = "parameterDrugSim",
                           accordionItem(
                             title = "Virus Selection",
                             status = "navy",
                             collapsed = FALSE,
                             # Selection of the viral family
                             selectizeInput(inputId = 'virusFamilyInput',
                                            # width = 400,
                                            multiple = FALSE,
                                            label = 'Virus Family',
                                            # choices = df.virus$Virus
                                            choices = c('')
                             ),
                             # selection of the virus depeding on the viral family
                             selectizeInput(inputId = 'virusInput',
                                            multiple = FALSE,
                                            label = 'Virus Name',
                                            choices = c('')
                             )
                             ,br()
                             ,br()
                             ,br()
                             ,br()
                             ,br()
                           ),
                           # Define the drug selection based on the previous viral family selection
                           accordionItem(
                             title = "Drug and Pharmacokinetic Parameters",
                             status = "navy",
                             collapsed = TRUE,
                             fluidRow(
                               column(width = 8, offset = 4,
                                      actionButton(inputId = "removeDosingRegimenDrug", label = "Remove", icon = tags$i(class = "fa-solid fa-minus"),
                                                   style="color: #fff; background-color: #001158; border-color: #001158"
                                                   , class = 'rightAlign')
                                      ,actionButton(inputId = "addDosingRegimenDrug", label = "Add", icon = tags$i(class = "fa-solid fa-plus"),
                                                    style="color: #fff; background-color: #001158; border-color: #001158"
                                                    , class = 'rightAlign')
                               )
                             ),
                             tabsetPanel(
                               id = "multipleDrugSelection",
                               tabPanel(
                                 "Drug 1",
                                 # Selection of the drug name, depending on the drug has been tested with the selected viral fmaily or virus 
                                 # It will check the existence of the in-vitro EC50/90 from the PPP-db
                                 selectizeInput(inputId = 'drugNameInput1',
                                                label = 'Drug Selection',
                                                choices = NULL,
                                                options = list(placeholder = "Select Drug")),
                                 # Control of the usage of the PopPK model library, depending on the combination of the drug and virus
                                 fluidRow(
                                   # Switch UI to define whether using model library or not
                                   column(width = 6,
                                          prettySwitch("modelSwitch1",label = "Using Model Library",value = FALSE,status = "primary",fill = TRUE)%>% 
                                            tooltip(., title = "Choose to use the population pharmacokinetic models for the selected drug.",
                                                    placement = "left")
                                   ),
                                   # Dynamic UI based on "modelSwitch" to show the selected model one-liner in the modal dialogue. Depending on the "modelSelectionPanel"
                                   column(6,
                                          conditionalPanel("input.modelSwitch1 == true", uiOutput("pkModelDetail1"))
                                   ) 
                                   
                                 ),
                                 # Dynamic UI based on "modelSwitch" to select the PopPK model selection from the selected drug and virus combination.
                                 conditionalPanel("input.modelSwitch1 == true", uiOutput("modelSelectPanel1")),
                                 
                                 # Selection of the administration route.
                                 selectInput("administrationRouteSelection1", "Route of Administration", choices = c("Intravenous"="IV", "Oral"), selected = "IV"),
                                 conditionalPanel("input.modelSwitch1 == false",
                                                  # Dynamic section for the oral administration drug.
                                                  uiOutput("oralPKParameter1"),
                                                  # Selection of the clearance, protein binding, and volume of distribution.
                                                  # These parameters are mandatory
                                                  # 06/27: (Decision Point) Extra action point, if there is parameter value generated by QSR model, appearance on UI?
                                                  fluidRow(
                                                    column(6,
                                                           numericInput("cl1", HTML("Clearance (L/h): <br/><br/>"), NA, min = 1e-10, max = 1100)%>% 
                                                             tooltip(., title = "The whole‑body elimination rate of the selected drug is reported for a standard patient profile.",
                                                                     placement = "left")
                                                           ,numericInput("proteinBinding1", "Protein Binding (%):", NA, min = 0, max = 100)%>% 
                                                             tooltip(., title = "The reversible attachment proportion of the selected drug to proteins in the plasma. Free drug is calculated as 100 - Protein Binding (%).",
                                                                     placement = "left")
                                                    ),
                                                    column(6,
                                                           numericInput("vdss1", "Volume of Distributions (L):", NA, min = 1e-10, max = 200)%>% 
                                                             tooltip(., title = "The extent of the selected drug partitions into extravascular compartmental sites vs. remaining in the plasma compartment.",
                                                                     placement = "left")
                                                           
                                                    )
                                                  )
                                 ),
                                 hr(),
                                 selectizeInput("tissueSelection1", "Target Sites", choices = c("Plasma", "Lung", "Liver", "Kidney"), multiple = TRUE, selected = "Plasma")%>% 
                                   tooltip(., title = "The available compartmental sites. The drug concentration of each site is scaled by its partition coefficient.",
                                           placement = "left")
                                 ,br()
                                 ,br()
                                 ,br()
                               )# end of tabPanel
                             )
                             
                           ),
                           accordionItem(
                             title = "Pharmacodynamics",
                             status = "navy",
                             collapsed = TRUE,
                             fluidRow(
                               column(12,
                                      selectInput("pdSelect", "Evaluation Method", choices = c("Probability of Target Attainment" = 'PTA', "Mechanistic Model"), selected = "PTA")
                               )
                             ),
                             conditionalPanel("input.pdSelect == 'PTA'", uiOutput("pdTargetPanelEmpirical"))
                             ,conditionalPanel("input.pdSelect == 'Mechanistic Model'", uiOutput("pdTargetPanelMechanistic"))
                             ,numericInput("modifyEC50", "In-vitro EC50 (mg/L):",value = NA,min = 0,max = 1e10)
                             ,br()
                             ,br()
                             ,br()
                           ),
                           accordionItem(
                             title = "Treatment",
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
                               tabPanel("Treatment 1",
                                        fluidRow(
                                          column(12,
                                                 prettySwitch("doseControl_1",label = "Dosing per Body Weight",value = TRUE,status = "primary",fill = TRUE),
                                                 selectizeInput("drugControl_1", label = "Dosing Drug", choices = NULL,
                                                                options = list(placeholder = "Select Drug"))
                                          )
                                        ),
                                        fluidRow(
                                          column(6,
                                                 # numericInput("init1_1_1", "Loading Dose (mg/kg):", value = 5, min = 0, max = 30, step = 1),
                                                 uiOutput("ld_1"),
                                                 numericInput("D1_1","Duration (day):",min = 1, max = 6, value = 6,step = 1)%>% 
                                                   tooltip(., title = "",
                                                           placement = "left"),
                                                 numericInput("Delay1_1",HTML("Delay (day): <br/><br/>"),min = 0, max = 6, value = 0,step = 1)
                                          ),
                                          column(6,
                                                 numericInput("amt1_1_1","Maintenance Dose (mg/kg):", min = 0, max = 30, value = 5, step = 1),
                                                 numericInput("ii1_1","Dosing Interval (h):",min = 1, max = 24,value=24, step=1),
                                                 numericInput("inf1_1","Infusion Duration (min):",min = 0, max = 600, value = 1,step = 1)
                                          )
                                        )
                               )
                             )
                           ),
                           accordionItem(
                             title = "Patient Settings",
                             status = "navy",
                             collapsed = TRUE,
                             fluidRow(
                               column(12,
                                      numericInput("bw", HTML("Body Weight (kg):<br/><br/>"), 70, min = 1, max = 200)%>% 
                                        tooltip(., title = "Patient body weight is incorporated as a covariate to adjust pharmacokinetic (PK) simulations. When using weight-based dosing weight is used to calculate the absolute dose.",
                                                placement = "left")
                                 
                               ),
                               hr(),
                               column(12,
                                      uiOutput("covariateList")
                                 
                               )
                             )
                           )
                           
                         )
                ),
                tabPanel(title = "Clinical Trial Design",
                         fluidRow(
                           # column(width = 8, offset = 4,
                           #        actionButton(inputId = "submitCT", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
                           #                     style="color: #fff; background-color: #001158; border-color: #001158"
                           #                     , class = 'rightAlign')
                           # )
                           column(width = 12, #offset = 6,
                                  # actionButton(inputId = "saveCT", label = "Save", icon = tags$i(class = "fa-solid fa-floppy-disk"),
                                  #              style="color: #fff; background-color: #001158; border-color: #001158"
                                  #              , class = 'rightAlign', width = '120px'),
                                  actionButton(inputId = "submitCT", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
                                               style="color: #fff; background-color: #001158; border-color: #001158"
                                               , class = 'rightAlign', width = '120px')
                           )
                         ),
                         accordion(
                           id = "clinicalTrialSelect",
                           accordionItem(
                             title = "Sample Size Estimation",
                             status = "navy",
                             collapsed = FALSE,
                             fluidRow(
                               column(width = 12,
                                      # 1. Selecting the endpoint for the treatment group
                                      selectizeInput(inputId = 'endpointCT',
                                                     # width = 400,
                                                     label = 'Viral Dynamics Endpoint Selection',
                                                     multiple = FALSE,
                                                     choices = c("Absolute Viral Load" = "AVL", "Area under Viral Dynamics Curve" = "AUC"), selected = "AVL")
                               ),
                               column(width = 12,
                                      fluidRow(
                                        column(6,
                                               # 0. Selecting the control group default as no drug 
                                               selectizeInput(inputId = 'controlSelectionCT',
                                                              # width = 400,
                                                              multiple = FALSE,
                                                              label = 'Control Group Selection',
                                                              choices = c("No Treatment", "Treatment 1"), selected = "No Treatment")
                                        ),
                                        column(6,
                                               # 1. Selecting the dosing regimen for the treatment group
                                               selectizeInput(inputId = 'treatmentSelectionCT',
                                                              # width = 400,
                                                              multiple = TRUE,
                                                              label = 'Treatment Group Selection',
                                                              choices = c("Treatment 1"), selected = "Treatment 1")
                                        )
                                      )
                               ),
                               column(width = 12,
                                      # 2. Selecting the statistical testing
                                      selectizeInput(inputId = 'testSelectionCT',
                                                     # width = 400,
                                                     multiple = FALSE,
                                                     label = 'Test Selection',
                                                     choices = c("Welch's t Test" = "t", "Wilcoxon Mann-Whitney U Test" = "wilcox"), 
                                                     selected = "t")
                               ),
                               br(),
                               column(width = 12,                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               
                                      HTML("<b style='margin-left: 15px;margin-top: 15px;margin-bottom: -20px;'>Allocation Ratio: </b>")
                               ),
                               column(width = 6,
                                      # 2.1. Selecting the proportion
                                      numericInput('controlGroupCT', 
                                                   label = 'Control Group',
                                                   value = 1, min = 1,max = 100)
                               ),
                               column(width = 6,
                                      # 2.1. Selecting the proportion
                                      numericInput('treatmentGroupCT', 
                                                   label = 'Treatment Group',
                                                   value = 1, min = 1,max = 100)
                               ),
                               # 3. Input the power and the significance level
                               column(width = 12,
                                      numericInput('powerCT', 
                                                   label = 'Power (%)',
                                                   value = 80, min = 1,max = 100)
                               ),
                               column(width = 12,
                                      numericInput('significanceCT', 
                                                   label = 'Significance Level (%)',
                                                   value = 5, min = 1,max = 100)
                               )
                               
                               
                               ,br(),
                               br(),
                               br(),
                               br(),
                               br(),
                               br()
                             )
                           )
                           ,accordionItem(
                             title = "Power Analysis",
                             status = "navy",
                             collapsed = TRUE,
                             fluidRow(
                               column(width = 12,
                                      # 1. Selecting the endpoint for the treatment group
                                      selectizeInput(inputId = 'endpointPower',
                                                     # width = 400,
                                                     multiple = FALSE,
                                                     label = 'Viral Dynamics Endpoint Selection',
                                                     choices = c("Absolute Viral Load" = "AVL", "Area under Viral Dynamics Curve" = "AUC"), selected = "AVL")
                               ),
                               column(width = 12,
                                      fluidRow(
                                        column(6,
                                               # 0. Selecting the control group default as no drug 
                                               selectizeInput(inputId = 'controlSelectionPower',
                                                              # width = 400,
                                                              multiple = FALSE,
                                                              label = 'Control Group Selection',
                                                              choices = c("No Treatment", "Treatment 1"), selected = "No Treatment")
                                        ),
                                        column(6,
                                               # 1. Selecting the dosing regimen for the treatment group
                                               selectizeInput(inputId = 'treatmentSelectionPower',
                                                              # width = 400,
                                                              multiple = TRUE,
                                                              label = 'Treatment Group Selection',
                                                              choices = c("Treatment 1"), selected = "Treatment 1")
                                        )
                                      )
                               ),
                               column(width = 12,
                                      # 2. Selecting the statistical testing
                                      selectizeInput(inputId = 'testSelectionPower',
                                                     # width = 400,
                                                     multiple = FALSE,
                                                     label = 'Test Selection',
                                                     choices = c("Welch's t Test" = "t", "Wilcoxon Mann-Whitney U Test" = "wilcox"), 
                                                     selected = "t")
                               ),
                               br(),
                               column(width = 12,                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               
                                      HTML("<b style='margin-left: 15px;margin-top: 15px;margin-bottom: -20px;'>Allocated Sample Size: </b>")
                               ),
                               column(width = 6,
                                      # 2.1. Selecting the proportion
                                      numericInput('controlGroupPower', 
                                                   label = 'Control Group',
                                                   value = 100, min = 1,max = 1e5)
                               ),
                               column(width = 6,
                                      # 2.1. Selecting the proportion
                                      numericInput('treatmentGroupPower', 
                                                   label = 'Treatment Group',
                                                   value = 100, min = 1,max = 1e5)
                               ),
                               # 3. Input the power and the significance level
                               
                               column(width = 12,
                                      numericInput('significancePower', 
                                                   label = 'Significance Level (%)',
                                                   value = 5, min = 1,max = 100)
                               ),
                               column(width = 12,
                                      numericInput('tolPower',
                                                   label = 'Total Number of Simulations',
                                                   value = 100, min = 1,max = 10000)
                               )
                               ,br(),
                               br(),
                               br(),
                               br(),
                               br(),
                               br()
                             )
                           )
                           
                         )
                         
                )
                
                
    )
    ,expandOnHover = TRUE
    ,collapsed = FALSE
  ),
  footer = bs4DashFooter(
    left = span(tagList(
      tags$img(src = "LU_logo.png", width = "80px")
      ,tags$img(src = "LACDR_logo.png", width = "80px")
      ,tags$p(
        "We would appreciate your invaluable feedback. For any inquiries, please email Qinhao Wu: ",
        tags$a(href = "mailto:q.wu@lacdr.leidenuniv.nl", "q.wu@lacdr.leidenuniv.nl")
      )
    )),
    right = "2025",
    fixed = TRUE
  ),
  controlbar = dashboardControlbar(
    id = "controlbar",
    collapsed = TRUE,
    overlay = TRUE,
    br(),
    accordion(
      id = "sideControl",
      width = 12,
      
      accordionItem(
        title = "Pharmacokinetic Settings",
        solidHeader = TRUE,
        collapsed = FALSE,
        fluidRow(
          column(12,
                 prettySwitch("logControl",label = "PK Plot Log",value = TRUE,status = "primary",fill = TRUE)
          )
        )
      )
    )
    
    
  ),
  
  body = dashboardBody(
    busy_start_up(
      loader = spin_epic("orbit", color = "#FFF"),
      text = "Loading PPP-COMPUTE...",
      mode = "auto",
      color = "#FFF",
      background = "#001158"
    ),
    
    use_theme(create_theme(
      bs4dash_layout(
        sidebar_width = "480px"
      )
    )),
    
    fluidRow(
      tabBox(id = "displayMain",
           status = "navy",type = "tab",
           title = tagList(actionButton(inputId = "saveSim", label = "Save", icon = tags$i(class = "fa-solid fa-floppy-disk"),
                                style="color: #fff; background-color: #001f3f; border-color: #fff"
                                , class = 'rightAlign', width = '120px'),
                           br()),
           # title = uiOutput("displayMainTitle"),
           width = 12,collapsible = FALSE,
                tabPanel(title = "Summary",
                         br(),
                         fluidRow(
                           box(width = 12,status = "navy", solidHeader = TRUE,collapsible = FALSE,title = uiOutput("summaryTitle"),
                               fluidRow(
                                 column(7,
                                        plotOutput("summaryPlot", height = "400px")),
                                 column(5,
                                        uiOutput("summaryPanel")
                                 )
                               )
                               
                           )
                         )
                         
                ),
                tabPanel(title = "Treatment 1",
                         br(),
                         
                         fluidRow(
                           box(width = 12,collapsible = FALSE,title = "Pharmacokinetics",
                               status = "navy",
                               solidHeader = TRUE,
                               fluidRow(
                                 column(7,
                                        uiOutput(paste0("PKTitle", 1)),
                                        plotOutput(paste0("PK1"),height="350px")
                                 ),
                                 column(5,
                                        uiOutput("rltTableTitle1"),
                                        rHandsontableOutput("rltSummary1", height = "100px"),
                                        uiOutput("pkSummaryTitle1"),
                                        rHandsontableOutput("pkSummaryTable1", height = "150px")
                                        
                                 )
                               )
                               
                           ),
                           box(width = 12,collapsible = FALSE,
                               title = uiOutput("secondTitle1"),
                               status = "olive",
                               solidHeader = TRUE,
                               fluidRow(
                                 column(7,
                                        uiOutput("PTAPlotTitle1"),
                                        # h6("Figure: PTA based on the free drug plasma concentration"),
                                        plotOutput("PTASteady1", height="450px")
                                 ),
                                 column(5,
                                        uiOutput("minMaxPTATableTitle1"),
                                        rHandsontableOutput("minMaxPTATable1")
                                 )
                               )
                           )
                         )
                )
    ))
    
  )#dashboardBody
)#ui
