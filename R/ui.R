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
  # sidebar = customSideBar,
  sidebar = dashboardSidebar(
    skin = "light",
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
                       # width = 400,
                       multiple = FALSE,
                       label = 'Virus Name',
                       # choices = df.virus$Virus
                       choices = c('SARS-CoV-2', 'HIV')
        ),
        br(),br(),br()
        
        # ,actionButton(inputId = "submitPara", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
        #               style="color: #fff; background-color: #001158; border-color: #001158"
        #               , class = 'rightAlign')
      ),
      
      accordionItem(
        title = "Drug and PK/PD Parameters",
        status = "navy",
        collapsed = TRUE,
        
        selectizeInput(inputId = 'drugNameInput',
                       # width = 400,
                       label = 'Drug Selection',
                       choices = c("")),
        selectizeInput(inputId = 'modelSelection',
                       # width = 400,
                       multiple = FALSE,
                       label = 'Model Library',
                       # choices = df.virus$Virus
                       choices = c("Select" = "",'Abacavir-Fauchet 2014-Pregnant Women' = "Abacavir_Fauchet_2014")
        ),
        numericInput("FBio", "Bioavailability (%):", 100, min = 0, max = 100)
        ,numericInput("cl", "Clearance (L/Hour):", 13, min = 1e-10, max = 1100)
        ,numericInput("vdss", "Volume of Distributions (L):", 0.84, min = 1e-10, max = 200)
        ,numericInput("proteinBinding", "Protein Binding (%):", 0, min = 0, max = 100)
        ,numericInput(inputId = "emax", "Emax (%)", 100, min = 0, max = 100)
        ,numericInput(inputId = 'ec50',
                      label = 'EC50 or IC50 (nmol/L)',value =50000)
      ),
      accordionItem(
        title = "Dosing Regimen",
        status = "navy",
        collapsed = TRUE,
        sliderInput("init1_1_1","Loading Dose (mg/kg):", min = 0, max = 30, value = 5, step = 1),
        sliderInput("amt1_1_1","Maintenance Dose (mg/kg):", min = 0, max = 30, value = 5, step = 1),
        sliderInput("D1_1","Duration (day):",min = 1, max = 6, value = 6,step = 1),
        sliderTextInput("ii1_1","Dosing Interval (h):",choices = c(3,6,8,12,24),selected=24,grid = TRUE)
      ),
      accordionItem(
        title = "Patient Settings",
        status = "navy",
        collapsed = TRUE,
        numericInput("bw", "Body weight (kg):", 70, min = 1, max = 200),
        actionButton(inputId = "submitPara", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
                     style="color: #fff; background-color: #001158; border-color: #001158"
                     , class = 'rightAlign')
      )
      
    ), #end of the first accordion
    # tabsetPanel(
    #   id = "sidebarTabSet",
    #   type = "pills",
    #   # vertical = TRUE,
    #   tabPanel("Customised Input",
    #            # icon = bsicons::bs_icon("shadows"),
    #            br(),
    #            accordion(
    #              id = "parameterDrugSim",
    #              accordionItem(
    #                title = "Virus Selection",
    #                status = "navy",
    #                collapsed = FALSE,
    #                selectizeInput(inputId = 'virusFamilyInput',
    #                               # width = 400,
    #                               multiple = FALSE,
    #                               label = 'Virus Family',
    #                               # choices = df.virus$Virus
    #                               choices = c()
    #                ),
    #                selectizeInput(inputId = 'virusInput',
    #                               # width = 400,
    #                               multiple = FALSE,
    #                               label = 'Virus Name',
    #                               # choices = df.virus$Virus
    #                               choices = c('SARS-CoV-2', 'HIV')
    #                )
    #                
    #                ,actionButton(inputId = "submitPara", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
    #                              style="color: #fff; background-color: #001158; border-color: #001158"
    #                              , class = 'rightAlign')
    #              ),
    #              
    #              accordionItem(
    #                title = "PK/PD Parameters",
    #                status = "navy",
    #                collapsed = TRUE,
    #                
    #                selectizeInput(inputId = 'drugNameInput',
    #                               # width = 400,
    #                               label = 'Drug Selection',
    #                               choices = c("")),
    #                selectizeInput(inputId = 'modelSelection',
    #                               # width = 400,
    #                               multiple = FALSE,
    #                               label = 'Model Library',
    #                               # choices = df.virus$Virus
    #                               choices = c("Select" = "",'Abacavir-Fauchet 2014-Pregnant Women' = "Abacavir_Fauchet_2014")
    #                ),
    #                numericInput("FBio", "Bioavailability (%):", 100, min = 0, max = 100)
    #                ,numericInput("cl", "Clearance (L/Hour):", 13, min = 1e-10, max = 1100)
    #                ,numericInput("vdss", "Volume of Distributions (L):", 0.84, min = 1e-10, max = 200)
    #                ,numericInput("proteinBinding", "Protein Binding (%):", 0, min = 0, max = 100)
    #                ,numericInput(inputId = "emax", "Emax (%)", 100, min = 0, max = 100)
    #                ,numericInput(inputId = 'ec50',
    #                              label = 'EC50/IC50 (nM)',value =50000)
    #              ),
    #              accordionItem(
    #                title = "Dosing Regimen",
    #                status = "navy",
    #                collapsed = TRUE,
    #                sliderInput("init1_1_1","Loading Dose (mg/kg):", min = 0, max = 30, value = 5, step = 1),
    #                sliderInput("amt1_1_1","Maintenance Dose (mg/kg):", min = 0, max = 30, value = 5, step = 1),
    #                sliderInput("D1_1","Duration (day):",min = 1, max = 6, value = 6,step = 1),
    #                sliderTextInput("ii1_1","Dosing Interval (h):",choices = c(3,6,8,12,24),selected=24,grid = TRUE)
    #              ),
    #              accordionItem(
    #                title = "Patient Settings",
    #                status = "navy",
    #                collapsed = TRUE,
    #                numericInput("bw", "Body weight (kg):", 70, min = 1, max = 200),
    #                actionButton(inputId = "submitPara", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
    #                             style="color: #fff; background-color: #001158; border-color: #001158"
    #                             , class = 'rightAlign')
    #              )
    #              
    #            ) #end of the first accordion
    #   )#end of the tabPanel 1
    #   # tabPanel("Model Library",
    #   #          br(),
    #   #          accordion(
    #   #            id = "parameterModel",
    #   #            accordionItem(
    #   #              title = "Publication",
    #   #              status = "navy",
    #   #              collapsed = FALSE,
    #   #              # numericInput("bw", "Body weight (kg):", 70, min = 1, max = 200),
    #   #              selectizeInput(inputId = 'modelSelection',
    #   #                             # width = 400,
    #   #                             multiple = FALSE,
    #   #                             label = 'Model Selection',
    #   #                             # choices = df.virus$Virus
    #   #                             choices = c("Select" = "",'Abacavir-Fauchet 2014-Pregnant Women' = "Abacavir_Fauchet_2014")
    #   #              )
    #   #              ,actionButton(inputId = "submitRefModel", label = "Simulate", icon = tags$i(class = "fa-solid fa-gear"),
    #   #                            style="color: #fff; background-color: #001158; border-color: #001158"
    #   #                            , class = 'rightAlign')
    #   #            ),
    #   #            accordionItem(
    #   #              title = "PK/PD Parameters",
    #   #              status = "navy",
    #   #              collapsed = FALSE,
    #   #              # selectizeInput(inputId = 'modelSelection',
    #   #              #                # width = 400,
    #   #              #                multiple = FALSE,
    #   #              #                label = 'Model Selection',
    #   #              #                # choices = df.virus$Virus
    #   #              #                choices = c("Select" = "",'Abacavir-Fauchet 2014-Pregnant Women' = "Abacavir_Fauchet_2014")
    #   #              # ),
    #   #              numericInput("FBioPublication", "Bioavailability (%):", 100, min = 0, max = 100)
    #   #              ,numericInput("clPublication", "Clearance (L/Hour):", 13, min = 1e-10, max = 1100)
    #   #              ,numericInput("vdssPublication", "Volume of Distributions (L):", 0.84, min = 1e-10, max = 200)
    #   #              ,numericInput("proteinBinding", "Protein Binding (%):", 0, min = 0, max = 100)
    #   #              ,numericInput(inputId = "emax", "Emax (%)", 100, min = 0, max = 100)
    #   #              ,numericInput(inputId = 'ec50',
    #   #                            label = 'EC50/IC50 (nM)',value =50000)
    #   #            )
    #   #          ) #end of the second accordion
    #   # )
    # ),
    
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
                tabPanel(title = "Summary Board",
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
                                 
                                 plotOutput("PK",height="400px")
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
                                 plotOutput("PTASteady"
                                            # ,height="400px"
                                 )
                               )
                           )
                         )
                         # fluidRow(
                         #   box(width = 4,collapsible = FALSE, title = "Volume of Distribution",
                         #       status = "navy",
                         #       solidHeader = TRUE,
                         #       shinycssloaders::withSpinner(
                         #         plotOutput("vdPlot", height = "200px", click = "plot_click_vd")
                         #       )),
                         #   box(width = 4,collapsible = FALSE, title = "Clearance",
                         #       status = "navy",
                         #       solidHeader = TRUE,
                         #       shinycssloaders::withSpinner(
                         #         plotOutput("clPlot", height = "200px", click = "plot_click_cl")
                         #       )),
                         #   box(width = 4,collapsible = FALSE, title = "EC50/IC50",
                         #       status = "orange",
                         #       solidHeader = TRUE,
                         #       # materialSwitch(inputId = "logEC50", label = "Log10",inline = TRUE, value = TRUE,
                         #       #                status = "default"),
                         #       shinycssloaders::withSpinner(
                         #         plotOutput("ecPlot", height = "200px", click = "plot_click_ab")
                         #       ))
                         # )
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
