#' Separate Save button script for app_RMS.R
#' It includes the save function for every modules which needs the Excel output
#' @author Qinhao Wu
#' @param resultData the result stack stored backend
#' @param tempWorkBook the created workbook from openxlsx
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