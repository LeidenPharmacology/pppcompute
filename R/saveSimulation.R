
#' Format simulation results for Excel download
#'
#' Writes formatted pharmacokinetic and pharmacodynamic simulation results
#' into an Excel workbook, creating one worksheet per selected simulation
#' tab and applying appropriate numeric and alignment styles.
#'
#' @param resultData A list of simulation result objects, typically produced
#'   by PK/PD simulation functions (e.g. `pkpdSimulationDynamic()`), where
#'   each element corresponds to a treatment tab.
#' @param controlFlow A list containing global application state, including
#'   treatment records, drug metadata, and simulation options.
#' @param tempWorkBook An `openxlsx` workbook object to which formatted
#'   result sheets will be added.
#' @param selectedTab Integer vector indicating which result tabs should be
#'   exported (default: `c(1)`).
#' @param input A Shiny `input` object (default: `input`), included for
#'   downstream extensibility and consistency with the reactive context.
#'
#' @details
#' For each selected tab, the function:
#' \enumerate{
#'   \item Creates a new worksheet named `"result<tabId>"`.
#'   \item Writes a descriptive header explaining the PK summary table.
#'   \item Writes the steady‑state pharmacokinetic summary table
#'   (`c_table`) using `openxlsx::writeDataTable()`.
#'   \item Applies predefined numeric and alignment styles for consistent
#'   presentation.
#' }
#'
#' The exported PK table typically includes steady‑state metrics such as
#' Cmin, Cmax, and AUC values across plasma and tissues (if available).
#'
#' This function is intended to be used as part of a Shiny download handler
#' to generate Excel reports for regulatory, clinical, or exploratory use.
#'
#' @return
#' The modified `openxlsx` workbook object containing the newly added
#' result worksheets.
#'
#' @examples
#' \dontrun{
#' wb <- openxlsx::createWorkbook()
#'
#' wb <- formatDownloadFile(
#'   resultData = results,
#'   controlFlow = controlFlow,
#'   tempWorkBook = wb,
#'   selectedTab = c(1, 2)
#' )
#'
#' openxlsx::saveWorkbook(wb, "PKPD_results.xlsx", overwrite = TRUE)
#' }
#'
#' @importFrom openxlsx addWorksheet writeData writeDataTable createStyle
#' @importFrom shiny reactiveValues
#' @importFrom tibble as_tibble
#' @export
formatDownloadFile <- function(resultData, controlFlow, tempWorkBook, selectedTab = c(1), input = input){
  saveStack <- reactiveValues()
  styleDigitNormal <- createStyle(numFmt = "0.0000")
  styleDigitPValue <- createStyle(numFmt = "0.000")
  styleDigitSpike <- createStyle(numFmt = "0.00")
  styleDigitMPN <- createStyle(numFmt = "0")
  dataSummaryGathering <- createStyle(halign = "right")
  dataSummaryLeft <- createStyle(halign = "left")
  
  print(selectedTab)
  for (id in as.numeric(selectedTab)){
    testDF <- resultData[[id]]
print(testDF)
    #write the input data in the first sheet, including the data file name
    # dataSheet <- openxlsx::addWorksheet(tempWorkBook, sheetName=paste("data",id))
    # openxlsx::writeData(tempWorkBook, paste("data",id), controlFlow)
    # 
    # openxlsx::writeData(tempWorkBook, paste("data",id), controlFlow$result[[id]]$fileName, startRow = 1, colNames = TRUE, rowNames = FALSE)
    # openxlsx::writeData(tempWorkBook, paste("data",id), controlFlow$result[[id]]$importTime, startRow = 2, colNames = TRUE, rowNames = FALSE)
    # openxlsx::writeData(tempWorkBook, paste("data",id), controlFlow$result[[id]]$dataInput, startRow = 3, colNames = TRUE, rowNames = FALSE)

    tempSheet <- openxlsx::addWorksheet(tempWorkBook, sheetName=paste("result",id))
    checkRow <- 2
    openxlsx::writeData(tempWorkBook, paste("result",id), ('Table: Pharmacokinetic simulation summary. The following parameters are measured under the steady state, labelled as "ss".' %>% as_tibble),startRow = checkRow, colNames = FALSE, rowNames = FALSE)
    checkRow <- checkRow + 1
    
    openxlsx::writeDataTable(tempWorkBook,paste("result",id),x = testDF$c_table,startRow = checkRow)
    # widthCount <- 1280
    # heightMeasure <- 1000
    # png(paste0("graph.png",id), width=widthCount, height=heightMeasure, units="px", res=600)  #output to png device
    # tempGGPlot <- pkVisualise(testDF, TRUE, controlFlow$ecSelect, controlFlow$drugRecord[[controlFlow$treatmentRecord[[id]]$drugSelect]]$fu !=1)
    # dev.off()  #important to shut down the active png device
    # openxlsx::insertImage(tempWorkBook, paste("result",id), paste0("graph",id, ".png"), startCol = 1, width=widthCount, height=heightMeasure,units="px")
    # 

    # print("step 3")
  }#end of gathering results for each sheet

  return(tempWorkBook)
}