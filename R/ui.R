library(bs4Dash)
# library(bsplus)
# library(bslib)
# library(bsicons)
library(htmltools)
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
# library(RxODE)
library(units)
library(DBI)
library(measurements)
library(purrr)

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
  "  '<strong>PPP-COMPUTE</strong> demo';",
  "})",
  ".observe(element, {",
  "  attributes: true ",
  "});",
  "});"
)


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
    tags$style(HTML(".js-irs-0 .irs-single, .js-irs-0 .irs-bar-edge, .js-irs-0 .irs-bar {background: #001158}")),
    tags$style(HTML(".js-irs-1 .irs-single, .js-irs-0 .irs-bar-edge, .js-irs-1 .irs-bar {background: #001158}")),
    tags$style(HTML(".js-irs-2 .irs-single, .js-irs-0 .irs-bar-edge, .js-irs-2 .irs-bar {background: #001158}")),
    tags$style(HTML(".js-irs-3 .irs-single, .js-irs-0 .irs-bar-edge, .js-irs-3 .irs-bar {background: #001158}")),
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
        br(),br(),br()
        ,br()
        ,br()
        ,br()
      ),
      
      accordionItem(
        title = "Drug and PK/PD Parameters",
        status = "navy",
        collapsed = TRUE,
        
        selectizeInput(inputId = 'drugNameInput',
                       label = 'Drug Selection',
                       choices = c("")),
        
        fluidRow(
          column(width = 11, #offset = 3,
                 prettySwitch("modelSwitch",label = "Using Model Library",value = FALSE,status = "primary",fill = TRUE)
                 # switchInput("modelSwitch",label = "Using Model Library",inline = FALSE,
                 #             width = "100%",
                 #             value = FALSE,labelWidth = "400px",handleWidth = "100px")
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
                 
                 ,numericInput("vdss", "Volume of Distributions (L):", 0.84, min = 1e-10, max = 200)
                 ,conditionalPanel("input.modelSwitch == true", uiOutput("pkModelDetail"))
          )
        )
        ,hr()
        ,selectInput("pdSelect", "PD Model", choices = c("Empirical", "Mechanistic"), selected = "Empirical")
        ,conditionalPanel("input.pdSelect == 'Empirical'", uiOutput("pdTargetPanelEmpirical"))
        ,conditionalPanel("input.pdSelect == 'Mechanistic'", uiOutput("pdTargetPanelMechanistic"))
      ),
      accordionItem(
        title = "PK/PD Target",
        status = "navy",
        collapsed = TRUE,
        # selectizeInput("targetSelection", label = "PK/PD Target", 
        #             choices = c("50% fT ≥ EC90","70% fT ≥ EC90","90% fT ≥ EC90",
        #                         "50% fT ≥ EC50","70% fT ≥ EC50","90% fT ≥ EC50"
        #                         ),
        #             selected = "50% fT ≥ EC90"),
        fluidRow(
          selectizeInput("targetThreshold", label = "PTA Threshold", 
                         choices = c("50%" = 0.5, "60%" = 0.6, "70%" = 0.7, "80%" = 0.8, "90%" = 0.9),width = "40%"),
          h5(HTML(paste("<br/><br/> fT ≥"))),
          selectizeInput("targetEC", label = "PTA Target", 
                         choices = c("EC90"),width = "40%")
        )
        ,br()
        ,br()
        ,br()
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
          # ,column(width = 5, #offset = 6,
          #        actionButton(inputId = "removeDosingRegimen", label = "Remove", icon = tags$i(class = "fa-solid fa-minus"),
          #                     style="color: #fff; background-color: #001158; border-color: #001158"
          #                     , class = 'rightAlign')
          # )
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
        # ,actionButton(inputId = "submitPara", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
        #              style="color: #fff; background-color: #001158; border-color: #001158"
        #              , class = 'rightAlign')
      )
      
    ), #end of the first accordion
    ,expandOnHover = TRUE
    ,collapsed = TRUE
  ),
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
        sidebar_width = "450px"
      )
    )),
    
    tabsetPanel(id = "displayMain",
                tabPanel(title = "Plan 1",
                         br(),
                         fluidRow(
                           box(width = 6,collapsible = FALSE,title = "Pharmacokinetics",
                               status = "navy",
                               # tags$h5("Pharmacokinetics"),
                               solidHeader = TRUE,
                               # br(),
                               sidebar = boxSidebar(
                                 id = "pkSidebar",
                                 width = 25,
                                 materialSwitch(inputId = "logControl", label = "Log10",inline = TRUE, value = TRUE,
                                                status = "warning")
                               ),
                               
                               shinycssloaders::withSpinner(
                                 
                                 plotOutput("PK1",height="400px")
                               )
                           ),
                           box(width = 6,collapsible = FALSE,title = "Probability of Target Attainment",
                               # tags$h5("Pharmacodynamics"),
                               status = "olive",
                               solidHeader = TRUE,
                               sidebar = boxSidebar(
                                 id = "pdSidebar",
                                 width = 25
                               ),
                               shinycssloaders::withSpinner(
                                 DT::DTOutput("minMaxPTATable1")
                               ),
                               hr(),
                               plotOutput("ECHist1",height = "120px"),
                               shinycssloaders::withSpinner(
                                 plotOutput("PTASteady1"
                                            # ,height="400px"
                                 )
                               )

                           )
                         )
                )
                # ,tabPanel(title = "Drug Information",
                #          value = "drugDataPanel",
                #          br(),
                #          fluidRow(style = "font-size: 75%",
                #                   box(width = 12,
                #                       collapsible = TRUE,status = "navy",
                #                       solidHeader = TRUE,
                #                       title = "Drug Candidates",
                #                       shinycssloaders::withSpinner(DT::DTOutput("drugCandidateTable"))
                #                   )),
                #          fluidRow(style = "font-size: 75%",
                #                   box(width = 12,
                #                       collapsible = TRUE,status = "olive",
                #                       solidHeader = TRUE,
                #                       title = "PK Parameters",
                #                       shinycssloaders::withSpinner(DT::DTOutput("drugPKTable"))
                #                   )
                #                   ,
                #                   box(width = 12,
                #                       collapsible = TRUE,status = "orange",
                #                       solidHeader = TRUE,
                #                       title = "EC50/IC50",
                #                       shinycssloaders::withSpinner(DT::DTOutput("drugICTable"))
                #                   )
                #          )#end of fluidRow
                #          
                # ),
                # selected = "Summary Board"
    )
    
  )#dashboardBody
)#ui
