# set up the QSPR
library(reticulate)

# It needs to be in a global environment setup

#' Initialize Python environment for PK prediction
#'
#' This function attempts to configure and validate a Python environment
#' required for pharmacokinetic (PK) prediction using the `calculate_pk`
#' Python module. It installs required Python dependencies, checks for
#' the presence of the `pkpredict` Conda environment, activates it, and
#' imports the `calculate_pk` module.
#'
#' The function is resilient to failure: if any step fails, it returns
#' `NULL` and reports that Python detection was unsuccessful.
#'
#' @details
#' The following Python packages are required:
#' \itemize{
#'   \item qsprpred (version 3.0.2)
#'   \item ml2json (version 0.3.2)
#' }
#'
#' Python version 3.10.14 is enforced via `reticulate::py_require()`.
#' The working directory is set to the directory of the active RStudio document.
#'
#' @return
#' A list with two elements:
#' \describe{
#'   \item{pyDetect}{Logical. `TRUE` if the Python environment was detected and loaded successfully, otherwise `FALSE`.}
#'   \item{calcpk}{Python module object for `calculate_pk`, or `NULL` if loading failed.}
#' }
#'
#' @examples
#' \dontrun{
#' result <- init_pk_python()
#' if (result$pyDetect) {
#'   result$calcpk$some_function()
#' }
#' }
#'
#' @import reticulate
#' @import rstudioapi
#' @export
pyDetect <- FALSE
tryCatch({
  py_require(c("qsprpred==3.0.2", "ml2json==0.3.2"), python_version = "3.10.14")
  pyDetect <- length("pkpredict" %in% conda_list())>0 # This is for the checking of environment
  use_condaenv("pkpredict")
  setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
  calcpk <- import("calculate_pk")
}, error = function(e) {
  pyDetect <- FALSE
  return(NULL)  # return something safe
})


#' Format numeric values with two decimal places
#'
#' Formats numeric input to always display exactly two decimal places,
#' suppressing scientific notation.
#'
#' @param x A numeric vector to be formatted.
#'
#' @return
#' A character vector representing the formatted numbers with two
#' decimal places.
#'
#' @details
#' This is a small convenience wrapper around [base::format()] using
#' `nsmall = 2` and `scientific = FALSE`. The return value is always
#' of type character.
#'
#' @examples
#' fmt(3)
#' fmt(c(1, 2.5, 10000))
#' fmt(0.1234)
#'
#' @export
fmt<-function(x){format(x,nsmall = 2,scientific = FALSE)}


#' Generate HTML summary text for dosing regimen
#'
#' Creates an HTML-formatted summary describing the dosing regimen
#' (loading dose, maintenance dose, dosing interval, and treatment
#' duration) based on Shiny input values for a given tab.
#'
#' @param input A Shiny `input` object containing dosing parameters
#'   and body weight (`bw`).
#' @param tabNo An integer or character identifier used to select
#'   tab-specific input values.
#'
#' @details
#' The following Shiny inputs are expected (constructed dynamically
#' using `tabNo`):
#' \itemize{
#'   \item `init1_1_<tabNo>`: Loading dose (per kg)
#'   \item `amt1_1_<tabNo>`: Maintenance dose (per kg)
#'   \item `ii1_<tabNo>`: Dosing interval (hours)
#'   \item `D1_<tabNo>`: Treatment duration (days)
#'   \item `bw`: Body weight (kg)
#' }
#'
#' Dose values are multiplied by body weight to obtain the total dose
#' in milligrams.
#'
#' @return
#' An HTML object (from [shiny::HTML()]) containing a formatted bullet
#' list summarizing the dosing regimen.
#'
#' @examples
#' \dontrun{
#' rltSummaryText(input, tabNo = 1)
#' }
#'
#' @importFrom shiny HTML isolate
#' @export
rltSummaryText <- function(input, tabNo){
  tempText <- HTML(paste("The dosing regimen includes:",
                         "<ul>",
                         "<li>Loading dose: ", isolate(input[[paste0("init1_1_", tabNo)]])*isolate(input$bw)," mg; 
                         Maintenance dose: ",isolate(input[[paste0("amt1_1_", tabNo)]])*isolate(input$bw)," mg;
                         Dosing interval: ", isolate(input[[paste0("ii1_", tabNo)]])," hours;
                         Treatment duration: ", isolate(input[[paste0("D1_", tabNo)]])," days;</li>",
                         "</ul>"))
  return(tempText)
}

# viral dynamics plot

#' Visualize viral dynamics over time
#'
#' Generates a ggplot visualization of viral load dynamics comparing
#' treatment versus no-treatment scenarios. The plot displays the median
#' viral load trajectory with uncertainty ribbons, a reference threshold,
#' and the timing of the first dose.
#'
#' @param virusExtra A list containing viral dynamics results. Must include:
#'   \itemize{
#'     \item `virus_qt`: A data frame with columns `Time`, `group`,
#'     `qt_025`, `qt_50`, and `qt_975`.
#'     \item `delayTime`: Numeric value indicating the time (days) of the first dose.
#'   }
#' @param Threshold Numeric. Viral load reference threshold to be displayed
#'   as a horizontal dashed line (default: `1e4`).
#' @param Unit Character string specifying the unit of viral load
#'   (default: `"Copies/mL"`).
#' @param timeLimit Numeric. Maximum time (days) shown on the x-axis.
#'
#' @details
#' The plot includes:
#' \itemize{
#'   \item Median viral load (`qt_50`) as a solid line.
#'   \item 95\% uncertainty interval (`qt_025`–`qt_975`) as a shaded ribbon.
#'   \item A horizontal dashed reference line at `Threshold`.
#'   \item A vertical dashed line indicating the first dose timing.
#' }
#'
#' The y-axis is displayed on a logarithmic (base-10) scale.
#'
#' @return
#' A `ggplot` object visualizing viral load dynamics over time.
#'
#' @examples
#' \dontrun{
#' viralDynamicsVisualise(
#'   virusExtra = virusExtra,
#'   Threshold = 1e4,
#'   Unit = "Copies/mL",
#'   timeLimit = 30
#' )
#' }
#'
#' @import ggplot2
#' @export
viralDynamicsVisualise <- function(virusExtra, Threshold = 1e4, Unit = "Copies/mL", timeLimit){
  delayTime <- virusExtra$delayTime
  vp <- c()
  vp <- ggplot(data=virusExtra$virus_qt,aes(x=Time, color = group, fill = group))+
    geom_line(aes(y=qt_50), linetype=1, linewidth=1)+
    geom_ribbon(aes(ymin=qt_025, ymax=qt_975), alpha = 0.2, colour = NA)+
    scale_color_manual(name = "",labels = c("No Treatment", "Treatment"), values = c("#E69965","#11772D")) +
    scale_fill_manual(name = "",labels = c("No Treatment", "Treatment"), values = c("#E69965","#11772D")) +
    xlab("Time (day)")+
    xlim(0, timeLimit)+
    theme_bw()+
    scale_y_log10(labels = power_of_ten_labels)+
    theme(legend.position = "bottom",legend.title = element_text(size = 15),legend.text = element_text(size = 15))+
    theme(axis.title.x = element_text(face = 'bold', size = 17),
          axis.title.y = element_text(face = 'bold', size = 17),
          axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
          strip.text.y = element_text(face = 'bold', size = 15),
          strip.text.x = element_text(face = 'bold', size = 15))
  
  vp <- vp+geom_text(aes(x=timeLimit, y=unique(Threshold), label = "Reference"), colour = "black", vjust = 1,size = 5, nudge_y = 0.6,nudge_x = -0.8) +
    annotate("segment", x=0, xend=timeLimit, y=Threshold, yend=Threshold, linetype="dashed", linewidth=1)
  vp <- vp+geom_text(aes(y=timeLimit, x=unique(delayTime), label = "First Dose"), colour = "orange", hjust = 0, size = 5, nudge_x = 0.1) +
    geom_vline(xintercept = unique(delayTime), linetype = "dashed", linewidth = 1, colour = "orange")
  vp <- vp+ ylab(paste0("Viral Load (", Unit,")"))
  return(vp)
}


#' Visualize viral load trajectories by treatment arm
#'
#' Generates a ggplot visualization of viral load dynamics across multiple
#' treatment arms, showing central tendency and uncertainty bands at
#' different quantile levels.
#'
#' @param virusExtra A data frame containing viral load summary statistics.
#'   Must include the following columns:
#'   \itemize{
#'     \item `time`: Time variable (days).
#'     \item `init`: Treatment arm identifier (used for color and fill).
#'     \item `mean_50`, `mean_25`, `mean_75`: Mean viral load estimates for
#'     the 50th, 25th, and 75th percentiles.
#'     \item `ci_lower_50`, `ci_upper_50`: Confidence interval bounds for the
#'     50th percentile.
#'     \item `ci_lower_25`, `ci_upper_25`: Confidence interval bounds for the
#'     25th percentile.
#'     \item `ci_lower_75`, `ci_upper_75`: Confidence interval bounds for the
#'     75th percentile.
#'   }
#' @param Threshold Numeric. Unused in the current implementation but kept
#'   for interface consistency with related visualization functions.
#' @param Unit Character string specifying the unit of viral load
#'   (default: `"Copies/mL"`).
#' @param timeLimit Numeric. Maximum time (days) shown on the x-axis.
#'
#' @details
#' The plot displays:
#' \itemize{
#'   \item Solid lines for the 50th percentile trajectory.
#'   \item Dashed lines for the 25th and 75th percentile trajectories.
#'   \item Shaded ribbons representing uncertainty around each percentile.
#' }
#'
#' The y-axis is displayed on a logarithmic (base-10) scale.
#'
#' @return
#' A `ggplot` object visualizing viral load dynamics by treatment arm.
#'
#' @examples
#' \dontrun{
#' viralCTVisualise(
#'   virusExtra = virusExtra,
#'   Unit = "Copies/mL",
#'   timeLimit = 30
#' )
#' }
#'
#' @import ggplot2
#' @export
viralCTVisualise <- function(virusExtra, Threshold = 1e4, Unit = "Copies/mL", timeLimit){
  vp <- c()
  vp <- ggplot(data=virusExtra,aes(x=time, color = init, fill = init))+
    geom_line(aes(y=mean_50),linetype=1, linewidth=1)+
    geom_ribbon(aes(ymin=ci_lower_50, ymax=ci_upper_50), alpha = 0.2, colour = NA)+
    geom_line(aes(y=mean_25),linetype=2, linewidth=1)+
    geom_ribbon(aes(ymin=ci_lower_25, ymax=ci_upper_25), alpha = 0.2, colour = NA)+
    geom_line(aes(y=mean_75),linetype=2, linewidth=1)+
    geom_ribbon(aes(ymin=ci_lower_75, ymax=ci_upper_75), alpha = 0.2, colour = NA)+
    scale_color_manual(name = "Arms",labels = c("No Treatment", "Treatment 1", "Treatment 2","Treatment 3","Treatment 4","Treatment 5"), values = c("#E69965","#3F78C1", "#C84D4C","#94C47D","#874290", "#888")) +
    scale_fill_manual(name = "Arms",labels = c("No Treatment", "Treatment 1", "Treatment 2","Treatment 3","Treatment 4","Treatment 5"), values = c("#E69965","#3F78C1", "#C84D4C","#94C47D","#874290", "#888")) +
    xlab("Time (Day)")+
    xlim(0, timeLimit)+
    theme_bw()+
    scale_y_log10(labels = power_of_ten_labels)+
    theme(legend.position = "bottom",legend.title = element_text(size = 15),legend.text = element_text(size = 15))+
    theme(axis.title.x = element_text(face = 'bold', size = 17),
          axis.title.y = element_text(face = 'bold', size = 17),
          axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
          axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
          strip.text.x = element_text(face = 'bold', size = 15))
  
  vp <- vp+ ylab(paste0("Viral Load (", Unit,")"))
  return(vp)
}


#' Generate base-10 exponent labels for logarithmic axes
#'
#' Converts numeric values to mathematical expressions of the form
#' \eqn{10^x}, suitable for labeling logarithmic axes in ggplot2.
#'
#' @param x A numeric vector of positive values, typically axis breaks
#'   on a log10 scale.
#'
#' @details
#' The function computes \code{log10(x)}, rounds the result to one decimal
#' place, and returns a parsed expression so that labels are rendered
#' using mathematical notation (e.g. \eqn{10^4}).
#'
#' This function is commonly used with \code{scale_y_log10(labels = ...)}
#' or \code{scale_x_log10(labels = ...)} in ggplot2.
#'
#' @return
#' A parsed expression vector suitable for use as ggplot axis labels.
#'
#' @examples
#' power_of_ten_labels(c(1e2, 1e3, 1e4))
#'
#' ggplot(mtcars, aes(x = wt, y = mpg)) +
#'   geom_point() +
#'   scale_y_log10(labels = power_of_ten_labels)
#'
#' @export
power_of_ten_labels <- function(x) {
  parse(text = paste0("10^", round(log10(x),digits = 1)))
}

# define the plot function outside of the server

#' Visualize pharmacokinetic concentration–time profiles
#'
#' Generates a ggplot visualization of pharmacokinetic (PK) concentration–
#' time profiles, optionally stratified by tissue, displayed with uncertainty
#' intervals and pharmacodynamic reference lines (EC50 or EC90).
#'
#' @param testDF A list containing PK simulation results. Expected elements:
#'   \itemize{
#'     \item `concentration_qt`: A data frame with columns `Time`, `qt_025`,
#'     `qt_50`, and `qt_975` for plasma concentrations.
#'     \item `tissue_qt`: (Optional) A data frame with columns `Time`, `Tissue`,
#'     `qt_025`, `qt_50`, and `qt_975` for tissue-specific concentrations.
#'     \item `ec50`: Numeric EC50 concentration (mg/L).
#'     \item `ec90`: Numeric EC90 concentration (mg/L).
#'   }
#' @param logCheck Logical. If `TRUE` (default), the y-axis is displayed on a
#'   log10 scale.
#' @param targetEC Character string specifying which efficacy threshold to
#'   display. Must be either `"EC50"` (default) or `"EC90"`.
#' @param freeDrug Logical. If `TRUE`, concentrations are labeled as free
#'   drug; otherwise, total concentrations are shown.
#'
#' @details
#' The visualization includes:
#' \itemize{
#'   \item Median concentration–time profile (`qt_50`) as a solid line.
#'   \item 95\% uncertainty interval (`qt_025`–`qt_975`) as a shaded ribbon.
#'   \item Optional stratification by tissue with separate colors and fills.
#'   \item A horizontal dashed reference line indicating EC50 or EC90.
#' }
#'
#' Time is converted from hours to days for plotting.
#'
#' @return
#' A `ggplot` object representing the PK concentration–time profile.
#'
#' @examples
#' \dontrun{
#' pkVisualise(
#'   testDF = pk_results,
#'   logCheck = TRUE,
#'   targetEC = "EC50",
#'   freeDrug = TRUE
#' )
#' }
#'
#' @import ggplot2
#' @importFrom shiny isTruthy
#' @export
pkVisualise <- function(testDF, logCheck = TRUE, targetEC = 'EC50', freeDrug){
  pk <- c()
  # y_length <- c()
  if(!isTruthy(testDF$tissue_qt)){
    # y_ength <- power_of_ten_labels(testDF$concentration_qt$qt_50)
    pk <- ggplot(data=testDF$concentration_qt,aes(x=Time/24))+
      geom_line(aes(y=qt_50), color = "#f46e32",linetype=1, linewidth=1)+
      geom_ribbon(aes(ymin=qt_025, ymax=qt_975), fill = "#f46e32", alpha = 0.2)+
      xlab("Time (day)")+
      theme_bw()+
      theme(legend.position = "none")+
      theme(axis.title.x = element_text(face = 'bold', size = 17),
            axis.title.y = element_text(face = 'bold', size = 17),
            legend.text=element_text(size=15),
            axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 15))
  }else{
    y_ength <- power_of_ten_labels(testDF$tissue_qt$qt_50)
    pk <- ggplot(data=testDF$tissue_qt,aes(x=Time/24))+
      geom_line(aes(y=qt_50, color = Tissue),linetype=1, linewidth=1)+
      geom_ribbon(aes(ymin=qt_025, ymax=qt_975, fill = Tissue), alpha = 0.2)+
      labs(color = "Site", fill = "Site")+
      xlab("Time (day)")+
      theme_bw()+
      theme(legend.position="bottom", legend.title = element_text(size = 15),legend.text = element_text(size = 15))+
      theme(legend.text=element_text(size=11), legend.box.margin = margin(t = -10))+
      theme(axis.title.x = element_text(face = 'bold', size = 17),
            axis.title.y = element_text(face = 'bold', size = 17),
            legend.text=element_text(size=15),
            axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 15))
  }
  
  # 03/07: When we use the protein binding from Mamada et al. We will show the "Free Plasma"
  # If there is no number, we assume 1 and show the "Total Plasma". We will also generate a warning message to indicate users.
  if(logCheck){
    pk <- pk+scale_y_log10(labels = power_of_ten_labels)
  }else{
    pk <- pk
  }
  # print(freeDrug)
  if(freeDrug){
    if(!isTruthy(testDF$tissue_qt)){
      pk <- pk+ylab("Free Plasma Concentration (mg/L)")
    }else{
      pk <- pk+ylab("Free Concentration (mg/L)")
    }
  }else{
    if(!isTruthy(testDF$tissue_qt)){
      pk <- pk+ylab("Total Plasma Concentration (mg/L)")
    }else{
      pk <- pk+ylab("Total Concentration (mg/L)")
    }
  }
  
  if(targetEC == 'EC90'){
      pk <- pk+geom_text(aes(x=max(testDF$concentration_qt$Time/24), y=unique(testDF$ec90), label = "EC90"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
        annotate("segment", x=0, xend=max(testDF$concentration_qt$Time/24), y=testDF$ec90, yend=testDF$ec90, linetype="dashed", linewidth=1)
  }else{
      pk <- pk+geom_text(aes(x=max(testDF$concentration_qt$Time/24), y=unique(testDF$ec50), label = "EC50"), colour = "black", vjust = 1, size = 5, nudge_y = 0) +
        annotate("segment", x=0, xend=max(testDF$concentration_qt$Time/24), y=testDF$ec50, yend=testDF$ec50, linetype="dashed", linewidth=1)
  }
  return(pk)
}


#' Create a dosing regimen summary table from Shiny inputs
#'
#' Constructs a tibble summarizing the dosing regimen for a given treatment
#' arm based on user-provided Shiny inputs, including drug name, doses,
#' dosing interval, and total number of doses.
#'
#' @param input A Shiny `input` object containing dosing parameters,
#'   body weight, and control flags.
#' @param tabNo An integer or character identifier indicating the treatment
#'   tab number from which inputs should be retrieved.
#'
#' @details
#' The function dynamically extracts Shiny inputs using `tabNo` to build
#' input IDs. It supports both weight-normalized and absolute dosing:
#' \itemize{
#'   \item If `doseControl_<tabNo>` is `FALSE`, doses are assumed to be
#'   entered as absolute milligram values.
#'   \item If `doseControl_<tabNo>` is `TRUE`, doses are assumed to be
#'   specified per kg body weight and are multiplied by `input$bw`.
#' }
#'
#' The number of doses is calculated as:
#' \deqn{\lfloor (D \times 24) / ii \rfloor}
#' where `D` is the treatment duration in days and `ii` is the dosing
#' interval in hours.
#'
#' @return
#' A tibble with one row containing the following columns:
#' \describe{
#'   \item{Treatment}{Treatment identifier (`tabNo`).}
#'   \item{Drug}{Selected drug name.}
#'   \item{Loading Dose (mg)}{Calculated loading dose in milligrams.}
#'   \item{Maintenance Dose (mg)}{Calculated maintenance dose in milligrams.}
#'   \item{Dosing Interval (h)}{Dosing interval in hours.}
#'   \item{Number of Doses}{Total number of administered doses.}
#' }
#'
#' @examples
#' \dontrun{
#' dosingRegimenTable(input, tabNo = 1)
#' }
#'
#' @importFrom shiny isolate
#' @importFrom tibble as_tibble
#' @importFrom readr parse_number
#' @export
dosingRegimenTable <- function(input, tabNo){
  
  tempRegimen <- c()
  tempRegimen[['Treatment']] <- tabNo
  tempRegimen[['Drug']] <- isolate(input[[paste0("drugNameInput", as.numeric(readr::parse_number(input[[paste0("drugControl_", tabNo)]])))]])
  if(!isolate(input[[paste0("doseControl_", tabNo)]])){
    tempRegimen[['Loading Dose (mg)']] <- isolate(input[[paste0("init1_1_", tabNo)]])
    tempRegimen[['Maintenance Dose (mg)']] <- isolate(input[[paste0("amt1_1_", tabNo)]])
  }else{
    tempRegimen[['Loading Dose (mg)']] <- isolate(input[[paste0("init1_1_", tabNo)]]*isolate(input$bw))
    tempRegimen[['Maintenance Dose (mg)']] <- isolate(input[[paste0("amt1_1_", tabNo)]]*isolate(input$bw))
  }
  
  tempRegimen[['Dosing Interval (h)']] <- isolate(input[[paste0("ii1_", tabNo)]])
  tempRegimen[['Number of Doses']] <- as.integer(floor(isolate(input[[paste0("D1_", tabNo)]]*24)%/%isolate(input[[paste0("ii1_", tabNo)]])))
  return(as_tibble(tempRegimen))
}

# 07/21: fix to the first drug tab; Need to be changed later
#' Visualize Probability of Target Attainment (PTA)
#'
#' Generates a combined visualization of Probability of Target Attainment (PTA)
#' versus concentration at steady state, together with a histogram of the
#' efficacy threshold distribution used in the simulation.
#'
#' @param testDF A list containing PTA results for a single drug. Expected
#'   elements include:
#'   \itemize{
#'     \item `pta50Steady`: Data frame of PTA results for EC50.
#'     \item `pta90Steady`: Data frame of PTA results for EC90.
#'     \item `drugNo`: Integer index identifying the drug in `controlFlow`
#'     history objects.
#'   }
#'   Each PTA data frame must contain the columns `Concentration`, `PTA`,
#'   and either `Threshold` or `Tissue`.
#' @param controlFlow A list of control parameters and historical data.
#'   Expected elements include:
#'   \itemize{
#'     \item `ecSelect`: Character string, either `"EC50"` or `"EC90"`,
#'     selecting which PTA data to visualize.
#'     \item `ecHist`: List of data frames containing EC90 distributions.
#'     \item `ec50Hist`: List of data frames containing EC50 distributions.
#'   }
#'
#' @details
#' The visualization is composed of two vertically stacked plots:
#' \enumerate{
#'   \item A line plot of PTA (%) versus concentration, stratified by
#'   efficacy threshold or tissue depending on the input data.
#'   \item A histogram showing the distribution of EC values used to
#'   compute PTA, truncated to the observed concentration range.
#' }
#'
#' When only a single tissue is present, stratification is performed by
#' efficacy threshold. When multiple tissues are present, PTA curves are
#' stratified by tissue instead.
#'
#' @return
#' A combined `ggplot` object (via [cowplot::plot_grid()]) containing the PTA
#' curve plot and the associated EC distribution histogram.
#'
#' @examples
#' \dontrun{
#' ptaVisualise(
#'   testDF = pta_results,
#'   controlFlow = control_settings
#' )
#' }
#'
#' @import ggplot2
#' @importFrom cowplot plot_grid
#' @export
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
      theme(legend.text=element_text(size=15), legend.box.margin = margin(t = -50))+
      guides(color = guide_legend(title = "Efficacy threshold"))+
      xlim(0, max(tempDF$Concentration))+
      theme(axis.title.x=element_blank(),
            axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.title.y = element_text(face = 'bold', size = 17),
            axis.text.y = element_text(face = 'bold', size = 15, color = 'black')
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
      theme(legend.text=element_text(size=15), legend.box.margin = margin(t = -50))+
      theme(legend.position="bottom", legend.title = element_text(size = 15),legend.text = element_text(size = 15))+
      guides(color = guide_legend(title = "Efficacy threshold"))+
      xlim(0, max(tempDF$Concentration))+
      theme(axis.title.x=element_blank(),
            axis.text.x=element_blank(),
            axis.ticks.x=element_blank(),
            axis.title.y = element_text(face = 'bold', size = 17),
            axis.text.y = element_text(face = 'bold', size = 15, color = 'black')
      )
  }
  
  widthTemp <- max(tempDF$Concentration)/17
  p2 <- ggplot()
  if(length(controlFlow$ecHist)>=1){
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
      theme(axis.title.x = element_text(face = 'bold', size = 17),
            axis.title.y = element_text(face = 'bold', size = 17),
            axis.text.x = element_text(face = 'bold', size = 15, color = 'black'),
            axis.text.y = element_text(face = 'bold', size = 15, color = 'black'),
            strip.text.x = element_text(face = 'bold', size = 15)
      )+
      xlab(paste0(controlFlow$ecSelect, " (mg/L)"))+
      ylab("Count")
    max_bin <- max(ggplot_build(p2)$data[[1]]$count)
    p2 <- p2 + ylim(0, max_bin+5)
  }
  
  return(plot_grid(p1,p2, align = "hv", ncol = 1, rel_heights = c(3/4, 1/4)))
}


#' Create a PTA summary table with minimum and maximum values
#'
#' Constructs a summary table describing the minimum and maximum
#' Probability of Target Attainment (PTA) and corresponding concentrations
#' for each site (plasma or tissue) at the selected efficacy threshold.
#'
#' @param testDF A list containing PTA summary results. Must include
#'   the element:
#'   \describe{
#'     \item{ptaMinMax}{A data frame with paired rows of minimum and maximum
#'     PTA results. Expected columns include `Concentration`, `PTA`,
#'     and `Threshold`, and optionally `Tissue`.}
#'   }
#' @param controlFlow A list of control parameters. Must include:
#'   \describe{
#'     \item{ecSelect}{Character string indicating the selected efficacy
#'     threshold (e.g. `"EC50"` or `"EC90"`).}
#'   }
#'
#' @details
#' The input `ptaMinMax` table is assumed to be organized such that:
#' \itemize{
#'   \item Odd-numbered rows correspond to minimum concentration / maximum PTA.
#'   \item Even-numbered rows correspond to maximum concentration / minimum PTA.
#' }
#'
#' If a `Tissue` column is present, results are reported by site.
#' Otherwise, the site is assumed to be `"Plasma"`.
#'
#' Column names are generated dynamically based on the selected
#' efficacy threshold.
#'
#' @return
#' A tibble with one row per site containing:
#' \describe{
#'   \item{Site}{Plasma or tissue name.}
#'   \item{Min<EC> (mg/L)}{Minimum concentration achieving maximum PTA.}
#'   \item{MaxPTA (\%)}{Maximum PTA value.}
#'   \item{Max<EC> (mg/L)}{Maximum concentration at minimum PTA.}
#'   \item{MinPTA (\%)}{Minimum PTA value.}
#'   \item{Target}{Efficacy threshold used (e.g. EC50 or EC90).}
#' }
#'
#' @examples
#' \dontrun{
#' ptaTable(
#'   testDF = pta_results,
#'   controlFlow = control_settings
#' )
#' }
#'
#' @importFrom tibble as_tibble
#' @export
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


#' Calculate individual Probability of Target Attainment (PTA)
#'
#' Computes the probability that a pharmacokinetic concentration profile
#' remains at or above a specified efficacy threshold.
#'
#' @param pkData A numeric vector of drug concentrations over time for
#'   an individual.
#' @param threshold Numeric. The efficacy threshold concentration
#'   (e.g. EC50 or EC90).
#'
#' @details
#' PTA is calculated as the proportion of concentration values that
#' meet or exceed the specified threshold:
#' \deqn{
#' \frac{\text{Number of concentrations } \ge \text{ threshold}}
#' {\text{Total number of concentrations}}
#' }
#'
#' @return
#' A numeric value between 0 and 1 representing the Probability of
#' Target Attainment (PTA).
#'
#' @examples
#' pk <- c(0.5, 1.2, 2.1, 0.9, 1.5)
#' calPTA(pk, threshold = 1)
#'
#' @export
calPTA <- function(pkData, threshold){
  numOver <- length(pkData[pkData >= threshold])
  return(numOver/length(pkData))
}


#' Calculate Area Under the Concentration–Time Curve (AUC)
#'
#' Computes the area under a concentration–time curve (AUC) using the
#' trapezoidal rule, assuming evenly spaced time intervals.
#'
#' @param pkData A numeric vector of drug concentrations ordered by time.
#' @param interval Numeric. Time interval between consecutive concentration
#'   measurements (default: 1).
#'
#' @details
#' The AUC is calculated using the linear trapezoidal method:
#' \deqn{
#' \mathrm{AUC} = \sum_{i=1}^{n-1}
#' \frac{(C_i + C_{i+1})}{2} \times \Delta t
#' }
#' where \(C_i\) and \(C_{i+1}\) are consecutive concentration values and
#' \(\Delta t\) is the time interval.
#'
#' This function assumes:
#' \itemize{
#'   \item Concentrations are ordered in time.
#'   \item Time intervals are constant.
#' }
#'
#' @return
#' A numeric value representing the area under the concentration–time curve
#' (AUC) in units of concentration × time (e.g. mg·h/L).
#'
#' @examples
#' pk <- c(0.5, 1.2, 2.0, 1.5)
#' calAUC(pk, interval = 1)
#'
#' @export
calAUC <- function(pkData, interval = 1){
  a <- pkData
  
  sumAUC <- 0
  for(i in 1:(length(a)-1)){
    # if(a[i]<a[i+1]){
    #   sumAUC <- sumAUC+(a[i]+a[i])*interval/2
    # }else{
    sumAUC <- sumAUC+(a[i]+a[i+1])*interval/2
    # }
  }
  return(sumAUC)
}


#' Summarize Probability of Target Attainment (PTA) across concentrations
#'
#' Computes population-level Probability of Target Attainment (PTA) across
#' a range of efficacy thresholds or exact EC values, based on individual
#' pharmacokinetic (PK) concentration–time profiles.
#'
#' @param pk_data A data frame containing individual PK simulation output.
#'   Must include at least the columns:
#'   \itemize{
#'     \item `id`: Individual identifier.
#'     \item `time`: Time (in hours).
#'     \item `C_centr`: Central compartment concentration.
#'   }
#' @param ec Numeric. Efficacy concentration (e.g. EC50 or EC90) used to
#'   generate threshold concentrations.
#' @param ptaTh Numeric vector of PTA probability thresholds (default:
#'   `c(0.5, 0.7, 0.9)`).
#' @param tau Numeric. Time window (hours) used for PTA calculation
#'   (default: 24).
#' @param steadyStay Logical. If `TRUE`, PTA is calculated using concentrations
#'   after `tau` (steady-state phase). If `FALSE`, PTA is calculated using
#'   concentrations up to `tau` (initial exposure).
#' @param exactEC Logical. If `TRUE`, PTA is calculated at exactly `ec`
#'   rather than across a range of multiples of `ec`.
#' @param ecName Character string used for labeling the efficacy threshold
#'   (default: `"EC90"`).
#'
#' @details
#' The function performs the following steps:
#' \enumerate{
#'   \item Generates a list of concentration thresholds as multiples of `ec`
#'   (from 0.25×EC to 2×EC), unless `exactEC = TRUE`.
#'   \item Computes individual PTA values using [calPTA()] for each threshold.
#'   \item Determines whether each individual meets the specified PTA
#'   requirement (`ptaTh`).
#'   \item Aggregates results across individuals to obtain population PTA
#'   percentages.
#' }
#'
#' PTA is expressed as the percentage of individuals achieving the target.
#'
#' @return
#' A data frame with the following columns:
#' \describe{
#'   \item{Concentration}{Threshold concentration (mg/L).}
#'   \item{PTA}{Population PTA expressed as a percentage.}
#'   \item{Threshold}{Character label describing the PTA target.}
#' }
summarisePTA <- function(pk_data, ec, ptaTh = c(0.5,0.7,0.9), tau = 24, steadyStay = FALSE, exactEC = FALSE, ecName = 'EC90'){
  
  result <- c()
  thList <- c(0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2)*ec
  
  if(steadyStay){
    #the PTA in the steady phase
    for(j in 1:length(ptaTh)){
      if(exactEC){
        thList <- c(ec)
      }
      indData <- pk_data %>% group_by(id) %>% group_split
      quantile_PTA <- data.frame(Concentration = thList, PTA = NA, Threshold = NA)
      
      tempInd <- matrix(0L, nrow = length(indData), ncol = length(thList))
      for(i in 1:length(indData)){
        tempIndSim <- indData[[i]]
        tempInd[i,] <- unlist(lapply(thList, function(x){calPTA(tempIndSim[tempIndSim$time>tau,]$C_centr, x)}))
      }
      
      tempInd <- ifelse(tempInd>=ptaTh[j], 1,0)
      tempPercentage <- colSums (tempInd, dims = 1)
      
      quantile_PTA$PTA <- tempPercentage/length(indData)*100 #to make it into percentage
      # quantile_PTA$Threshold <- as.factor(ptaTh[j]*100)
      quantile_PTA$Threshold <- paste0(ptaTh[1]*100, "% fT ≥ ", ecName)
      result <- rbind(result, quantile_PTA)
    }
    
  }else{
    #the PTA in the first 24 hours
    for(j in 1:length(ptaTh)){
      if(exactEC){
        thList <- c(ec)
      }
      indData <- pk_data %>% group_by(id) %>% group_split
      quantile_PTA <- data.frame(Concentration = thList, PTA = NA, Threshold = NA)
      
      tempInd <- matrix(0L, nrow = length(indData), ncol = length(thList))
      for(i in 1:length(indData)){
        tempIndSim <- indData[[i]]
        tempInd[i,] <- unlist(lapply(thList, function(x){calPTA(tempIndSim[tempIndSim$time<=tau,]$C_centr, x)}))
      }
      
      tempInd <- ifelse(tempInd>=ptaTh[j], 1,0)
      tempPercentage <- colSums (tempInd, dims = 1)
      
      quantile_PTA$PTA <- tempPercentage/length(indData)*100 #to make it into percentage
      # quantile_PTA$Threshold <- as.factor(ptaTh[j]*100)
      quantile_PTA$Threshold <- paste0(ptaTh[1]*100, "% fT ≥ ", ecName)
      result <- rbind(result, quantile_PTA)
    }
  }
  
  return(result)
}


#' Estimate efficacy concentration difference from PTA target
#'
#' Computes the difference between the population Probability of Target
#' Attainment (PTA) and a specified PTA target across a range of
#' concentration thresholds. This function is typically used as an
#' objective function when estimating EC values from PTA criteria.
#'
#' @param thList Numeric vector of candidate concentration thresholds
#'   (e.g. multiples of EC50 or EC90).
#' @param pta Numeric. Target PTA percentage (e.g. 90 for 90% PTA).
#' @param indData A list of individual PK data frames, usually obtained
#'   via `dplyr::group_split()`. Each data frame must contain columns
#'   `time` and `C_centr`.
#' @param ptaTh Numeric. Individual-level PTA cutoff used to determine
#'   target attainment (e.g. 0.9).
#' @param tau Numeric. Time threshold (hours) defining the analysis window.
#'   Only concentrations after `tau` are used.
#'
#' @details
#' For each individual and each concentration in `thList`, the function:
#' \enumerate{
#'   \item Computes individual PTA using [calPTA()].
#'   \item Determines whether the PTA meets or exceeds `ptaTh`.
#'   \item Aggregates results across individuals to calculate population PTA.
#' }
#'
#' The returned value represents the difference between the calculated
#' population PTA (%) and the target `pta`. A value of zero indicates that
#' the PTA target has been met exactly.
#'
#' This structure makes the function suitable for root-finding or
#' optimization routines when estimating EC values from PTA targets.
#'
#' @return
#' A numeric vector of differences between calculated PTA (%) and the
#' target PTA (`pta`) for each concentration in `thList`.
#'
#' @examples
#' \dontrun{
#' calEC(
#'   thList = seq(0.5, 2, by = 0.25),
#'   pta = 90,
#'   indData = pk_by_individual,
#'   ptaTh = 0.9,
#'   tau = 24
#' )
#' }
#'
#' @export
calEC <- function(thList, pta, indData, ptaTh, tau){
  
  
  tempInd <- matrix(0L, nrow = length(indData), ncol = length(thList))
  for(i in 1:length(indData)){
    tempIndSim <- indData[[i]]
    tempInd[i,] <- unlist(lapply(thList, function(x){calPTA(tempIndSim[tempIndSim$time>tau,]$C_centr, x)}))
  }
  
  tempInd <- ifelse(tempInd>=ptaTh, 1,0)
  tempPercentage <- colSums(tempInd, dims = 1)
  
  value <- tempPercentage/length(indData)*100 #to make it into percentage
  
  return(value-pta)
}


#' Estimate EC values for multiple PTA targets via root finding
#'
#' Estimates efficacy concentrations (EC values) corresponding to multiple
#' population PTA targets by numerically solving for the concentration at
#' which the specified PTA criterion is met.
#'
#' @param pk_data A data frame containing individual PK simulation results.
#'   Must include at least the columns:
#'   \itemize{
#'     \item `id`: Individual identifier.
#'     \item `time`: Time (hours).
#'     \item `C_centr`: Central compartment concentration.
#'   }
#' @param ec Numeric. Initial efficacy concentration (e.g. EC90) used to
#'   define the search interval for root finding.
#' @param ptaTh Numeric vector of individual-level PTA cutoffs
#'   (default: `c(0.5, 0.7, 0.9)`).
#' @param tau Numeric. Time threshold (hours) defining the analysis window
#'   for PTA calculations (default: 24).
#' @param steadyStay Logical. Included for interface consistency but not
#'   currently used in the computation.
#' @param exactEC Logical. Included for interface consistency but not
#'   currently used in the computation.
#' @param ptaTarget Numeric vector of population-level PTA targets expressed
#'   as proportions (default: `c(0.8, 0.9, 0.95, 0.99)`).
#'
#' @details
#' For each combination of individual-level PTA threshold (`ptaTh`) and
#' population PTA target (`ptaTarget`), the function:
#' \enumerate{
#'   \item Splits individual PK profiles by subject.
#'   \item Uses [stats::uniroot()] with [calEC()] as the objective function
#'   to solve for the concentration achieving the desired population PTA.
#'   \item Stores the resulting EC value alongside the PTA target.
#' }
#'
#' Root finding is performed over the interval \code{[0, 10 × ec]}.
#'
#' @return
#' A data frame containing:
#' \describe{
#'   \item{Concentration}{Estimated EC value (mg/L).}
#'   \item{PTA}{Target population PTA expressed as a percentage.}
#'   \item{Threshold}{Label describing the individual-level PTA criterion.}
#' }
#'
#' @examples
#' \dontrun{
#' summarisePTA.Full.Check(
#'   pk_data = pk_results,
#'   ec = 1.5,
#'   ptaTh = c(0.7, 0.9),
#'   tau = 24,
#'   ptaTarget = c(0.9, 0.95)
#' )
#' }
#'
#' @importFrom dplyr group_by group_split
#' @importFrom stats uniroot
#' @export
summarisePTA.Full.Check <- function(pk_data, ec, ptaTh = c(0.5,0.7,0.9), tau = 24, steadyStay = FALSE, exactEC = FALSE, ptaTarget = c(0.8,0.9,0.95,0.99)){
  result <- c()
  #the PTA in the steady phase
  for(j in 1:length(ptaTh)){
    
    if(exactEC){
      thList <- c(ec)
    }
    indData <- pk_data %>% group_by(id) %>% group_split
    for(k in 1:length(ptaTarget)){
      quantile_PTA <- data.frame(Concentration = NA, PTA = NA, Threshold = NA)
      
      tempSol <- uniroot(calEC, interval = c(0, 10)*ec, pta = ptaTarget[k], indData = indData, ptaTh = ptaTh[j], tau = tau)
      
      quantile_PTA$PTA <- ptaTarget[k]*100
      quantile_PTA$Concentration <- tempSol$root
      quantile_PTA$Threshold <- paste0(ptaTh[1]*100, "% fT ≥ EC90")
      result <- rbind(result, quantile_PTA)
    }
    
  }
  return(result)
}


#' Determine time above a viral load threshold
#'
#' Identifies the last time point at which a viral load trajectory
#' remains above a specified threshold.
#'
#' @param quantile_virus A data frame containing viral load quantiles
#'   over time. Must include a `Time` column and at least one viral load
#'   column specified by `column`.
#' @param threshold Numeric. Viral load threshold of interest.
#' @param column Character string specifying the column in
#'   `quantile_virus` to use for comparison (default: `"qt_50"`).
#'
#' @details
#' The function subsets rows where the selected viral load quantile
#' exceeds `threshold` and returns the corresponding last time point.
#' If the viral load never exceeds the threshold, the function returns 0.
#'
#' This helper is commonly used to quantify duration of viral suppression
#' or time above detection/reference limits.
#'
#' @return
#' A numeric value representing the last time (from `Time`) at which the
#' viral load exceeds the specified threshold. Returns `0` if the
#' threshold is never exceeded.
calVLThreshold <- function(quantile_virus, threshold, column = "qt_50"){
  vlLast <- quantile_virus[quantile_virus[[column]] >threshold,]
  # print(vlLast)
  if(nrow(vlLast)!=0){
    return(vlLast$Time[nrow(vlLast)])
  }else{
    return(0)
  }
  
}


#' Calculate minimum steady-state concentration with uncertainty
#'
#' Computes the minimum steady-state concentration based on the median
#' (50th percentile) and corresponding uncertainty bounds (2.5th and
#' 97.5th percentiles), formatted as a single character string.
#'
#' @param quantile_concentration A data frame containing concentration
#'   quantiles over time. Must include the columns `Time`, `qt_025`,
#'   `qt_50`, and `qt_975`.
#' @param steadyTime Numeric. Time (same units as `Time`) indicating the
#'   start of the steady-state period.
#' @param digits Integer. Number of digits to round and display
#'   (default: 2).
#'
#' @details
#' Only time points with `Time >= steadyTime` are used. The function
#' extracts the minimum value from each quantile and formats the result
#' as:
#' \preformatted{
#' Median (Lower, Upper)
#' }
#'
#' @return
#' A character string summarizing the minimum steady-state concentration
#' and its uncertainty.
#'
#' @examples
#' \dontrun{
#' calMinQuantile(quantile_concentration, steadyTime = 72)
#' }
#'
#' @export
calMinQuantile <- function(quantile_concentration, steadyTime, digits = 2){
  cmin <- min(quantile_concentration$qt_50[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  cmin025 <- min(quantile_concentration$qt_025[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  cmin975 <- min(quantile_concentration$qt_975[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  
  return(paste0(format(cmin, nsmall = digits), " (",format(cmin025, nsmall = digits),", ",format(cmin975, nsmall = digits),")"))
}

#' Calculate maximum steady-state concentration with uncertainty
#'
#' Computes the maximum steady-state concentration based on the median
#' (50th percentile) and corresponding uncertainty bounds (2.5th and
#' 97.5th percentiles), formatted as a single character string.
#'
#' @param quantile_concentration A data frame containing concentration
#'   quantiles over time. Must include the columns `Time`, `qt_025`,
#'   `qt_50`, and `qt_975`.
#' @param steadyTime Numeric. Time (same units as `Time`) indicating the
#'   start of the steady-state period.
#' @param digits Integer. Number of digits to round and display
#'   (default: 2).
#'
#' @details
#' Only time points with `Time >= steadyTime` are considered. The function
#' extracts the maximum value from each quantile and formats the result
#' as:
#' \preformatted{
#' Median (Lower, Upper)
#' }
#'
#' @return
#' A character string summarizing the maximum steady-state concentration
#' and its uncertainty.
#'
#' @examples
#' \dontrun{
#' calMaxQuantile(quantile_concentration, steadyTime = 72)
#' }
#'
#' @export
calMaxQuantile <- function(quantile_concentration, steadyTime, digits = 2){
  cmax <- max(quantile_concentration$qt_50[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  cmax025 <- max(quantile_concentration$qt_025[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  cmax975 <- max(quantile_concentration$qt_975[quantile_concentration$Time >= steadyTime]) %>% round(., digits = digits)
  
  return(paste0(format(cmax, nsmall = digits), " (",format(cmax025, nsmall = digits),", ",format(cmax975, nsmall = digits),")"))
}


#' Calculate steady-state AUC using concentration quantiles
#'
#' Computes a steady-state AUC-like metric using concentration quantiles
#' between two time points and formats the result with uncertainty bounds.
#'
#' @param quantile_concentration A data frame containing concentration
#'   quantiles over time. Must include the columns `Time`, `qt_025`,
#'   `qt_50`, and `qt_975`.
#' @param steadyTime Numeric. Start time of the steady-state interval.
#' @param interval Numeric. Length of the interval over which the AUC
#'   is calculated (default: 24).
#' @param partition Numeric. Scaling factor applied to concentrations
#'   (default: 1).
#' @param digits Integer. Number of digits to round and display
#'   (default: 2).
#'
#' @details
#' The function calculates the difference in concentration between
#' `steadyTime` and `steadyTime + interval` for each quantile, multiplied
#' by `partition`. If the interval extends beyond the simulation horizon,
#' `steadyTime` is adjusted automatically.
#'
#' The output is formatted as:
#' \preformatted{
#' Median (Lower, Upper)
#' }
#'
#' @return
#' A character string summarizing the steady-state AUC estimate and its
#' uncertainty.
#'
#' @examples
#' \dontrun{
#' calAUCQuantile(
#'   quantile_concentration,
#'   steadyTime = 72,
#'   interval = 24
#' )
#' }
#'
#' @export
calAUCQuantile <- function(quantile_concentration, steadyTime, interval = 24, partition = 1, digits = 2){

  if(steadyTime+interval > max(quantile_concentration$Time)){
    steadyTime <- max(quantile_concentration$Time) - interval
  }
  AUC <- (quantile_concentration$qt_50[quantile_concentration$Time == (steadyTime+interval)]*partition - quantile_concentration$qt_50[quantile_concentration$Time == steadyTime]*partition) %>% round(., digits = digits)
  AUC025 <- (quantile_concentration$qt_025[quantile_concentration$Time == (steadyTime+interval)]*partition - quantile_concentration$qt_025[quantile_concentration$Time == steadyTime]*partition) %>% round(., digits = digits)
  AUC975 <- (quantile_concentration$qt_975[quantile_concentration$Time == (steadyTime+interval)]*partition - quantile_concentration$qt_975[quantile_concentration$Time == steadyTime]*partition) %>% round(., digits = digits)
  
  return(paste0(format(AUC, nsmall = digits), " (",format(AUC025, nsmall = digits),", ",format(AUC975, nsmall = digits),")"))
}



#' One‑compartment PK model with first‑order absorption
#'
#' Character string defining a one‑compartment pharmacokinetic (PK) model
#' with first‑order absorption, first‑order elimination, and free‑drug
#' concentration calculation.
#'
#' @details
#' The model includes:
#' \itemize{
#'   \item A depot compartment with first‑order absorption (`Ka`).
#'   \item A central compartment with first‑order clearance.
#'   \item Inter‑individual variability on clearance and volume.
#'   \item Free drug concentration calculated using fraction unbound (`fu`).
#' }
#'
#' Model equations:
#' \itemize{
#'   \item \eqn{C_\mathrm{centr} = \text{centr} / V_c \times f_u}
#'   \item \eqn{k_e = CL / V_c}
#' }
#'
#' This string is intended to be passed to an ODE solver such as
#' \pkg{mrgsolve} or \pkg{rxode2}.
#'
#' @format
#' A character string containing model code.
#'
#' @examples
#' \dontrun{
#' mod <- mrgsolve::mcode("one_comp", oneCompartment)
#' }
#'
#' @export
oneCompartment <- "    
    Vc <- tv.Vc*exp(eta.Vc)
    C_centr <- centr/Vc * fu # free drug concentration
    CL <-  tv.CL*exp(eta.CL) ## This is coded as a variable in the model
    ke <- CL/Vc
    
    d/dt(depot) <- -Ka*depot
    d/dt(centr) <- Ka*depot*FBio - ke*centr"


#' Target‑cell limited viral dynamics model with drug effect
#'
#' Character string defining a classical target‑cell limited (TCL)
#' viral dynamics model with a pharmacodynamic drug effect on viral
#' production.
#'
#' @details
#' The model represents interactions between:
#' \itemize{
#'   \item Target cells (`T`)
#'   \item Infected cells (`I`)
#'   \item Free virus (`V`)
#' }
#'
#' Drug effect is modeled using an Emax relationship:
#' \deqn{
#' E = \frac{E_{\max} C^\gamma}{EC_{50}^\gamma + C^\gamma}
#' }
#'
#' Inter‑individual variability is applied to key viral parameters
#' (`beta`, `delta`, `rho`).
#'
#' An auxiliary state `auc` accumulates viral load over time.
#'
#' @format
#' A character string containing model code.
#'
#' @examples
#' \dontrun{
#' mod <- mrgsolve::mcode("tcl", tclModel)
#' }
#'
#' @export
tclModel <- "
      E   = (emax*C_centr^gamma)/(ec50^gamma+C_centr^gamma);

      beta = beta*exp(eta.b);
      delta = delta*exp(eta.d);
      rho = rho*exp(eta.r);

      d/dt(T)       = -beta*V*T;
      d/dt(I)       = beta*V*T - delta*I;
      d/dt(V)       = (1-E)*rho*I - c*V;

      d/dt(auc) = V;
      auc(0) = 0
    "


#' Extended clinical target‑cell limited viral dynamics model
#'
#' Character string defining an extended clinical viral dynamics model,
#' incorporating eclipse and productive infection stages, immune‑mediated
#' effects, and time‑dependent killing.
#'
#' @details
#' This model extends the classical TCL framework by including:
#' \itemize{
#'   \item Eclipse phase (`Ie`)
#'   \item Productively infected cells (`Ip`)
#'   \item Resistant target cells (`R`)
#'   \item Time‑dependent enhanced clearance after treatment onset
#' }
#'
#' Drug effect is applied to virus production via an Emax function
#' using free drug concentration.
#'
#' A time‑dependent flag activates additional killing after a fixed delay.
#'
#' The `auc` state accumulates viral load over time for downstream metrics.
#'
#' @format
#' A character string containing model code.
#'
#' @examples
#' \dontrun{
#' mod <- mrgsolve::mcode("clinical_tcl", clinicalTCL)
#' }
#'
#' @export
clinicalTCL <- "

    beta = beta*exp(eta.b);
    delta = delta*exp(eta.d);
    rho = rho*exp(eta.r);

    E = (emax*C_centr^gamma)/(ec50^gamma+C_centr^gamma);

    if (time < 15.9){
      flag <- 0
    } else {
      flag <- 1
    }

    d/dt(T)  = -beta*T*V - psi*Ip*T + rho*R;
    d/dt(R)  = psi*Ip*T - rho*R;
    d/dt(Ie) = beta*T*V - kappa*Ie;
    d/dt(Ip) = kappa*Ie - delta*Ip - flag*m*Ip;
    d/dt(V)  = (1-E)*pi*Ip - c*V;
    d/dt(auc)   <- V
    auc(0) = 0

    "

