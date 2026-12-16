
#---------------------------------
#Data setup
#----------------------------------

#Roxygen header
#'Bycatch estimation data setup
#'
#'Sets global conditions, makes a preliminary data summary and data checks (make plots and tables of the data).
#'
#'
#' @param obsdat  Observer data set
#' @param logdat Logbook data set
#' @param yearVar Character. The column name of the year variable in \code{obsdat} and \code{logdat}. Both input files must contain the same variable name for year.
#' @param latitudeVar Optional name of latitude column, to get spatial plots.
#' @param longitudeVar Optional name of longitude column, to get spatial plots.
#' @param spatialBin Optional. If latitude and longitude are provided, this is the size of the spatial bin in degrees to use for spatial plots. Default is 1 degree.
#' @param obsEffort Character. The column name of the effort variable in \code{obsdat}. This variable must have the same effort units as \code{logEffort}
#' @param logEffort Character. The column name of the effort variable in \code{logdat}. Optional and only used when estimating bycatch. This variable must have the same effort units as \code{obsEffort}
#' @param obsCatch Character vector. The name of the column(s) in \code{obsdat} that contain catch. If it is a vector, order of variable names must follow the same order as names provided in \code{common} and \code{sp}
#' @param catchUnit Character vector. Give units of catch (e.g., number) to go in plot labels. Must be a vector of the same length as \code{sp}
#' @param catchType Character vector. Give type of catch (e.g., dead discards) to go in plot labels. Must be a vector of the same length as \code{sp}
#' @param logNum Character vector. The name of the column in \code{logdat} that gives the number of sample units (e.g., trips or sets). If the logbook data is not aggregated (i.e. each row is a sample unit) set value to NA
#' @param sampleUnit Character. What is the sample unit in \code{logdat}? e.g. sets or trips.
#' @param factorVariables Character vector. Specify which variables should be interpreted as categorical, ensuring factor format on these variables. These variables must have identical names and factor levels in \code{obsdat} and \code{logdat}
#' @param numericVariables Character vector. Specify which variables should be interpreted as numeric. These variables must have identical names in \code{obsdat} and \code{logdat}. If there are no numeric variables, set numericVariables=NA.
#' @param EstimateBycatch Logical. Defaults to TRUE. If TRUE, you must provide logbook data or some other source of total effort to \code{logdat}. FALSE will produced data summaries of \code{obsdat} only.
#' @param baseDir Character. A directory to save output. Defaults to current working directory.
#' @param runName Characer. Give a name to the run, which will be used to set up a directory for the outputs
#' @param runDescription Character. Brief summary of the run, which will be used to set up a directory for the outputs
#' @param common Character vector. Provide a common name for the species used in output filess. Can be a vector of names to do multiple species at the same time.
#' @param sp  Character vector. Provide a scientific name for the species used in output files. Can be a vector of names to do multiple species at the same time
#' @param reportType Character. Choose type of report to be produced. Options are html (default), pdf or both.
#' @import ggplot2 parallel dplyr doParallel foreach utils tidyverse parallelly
#' @importFrom stats median
#' @export
#' @keywords Fitting functions
#' @examples
#' \dontrun{
#' library(BycatchEstimator)
#'setupObj<-bycatchSetup(
#' obsdat = obsdatExample,
#' logdat = logdatExample,
#' yearVar = "Year",
#' latitudeVar = NULL,
#' longitudeVar = NULL,
#' spatialBin = 1,
#' obsEffort = "sampled.sets",
#' logEffort = "sets",
#' obsCatch = "Catch",
#' catchUnit = "number",
#' catchType = "dead discard",
#' logNum = NA,
#' sampleUnit = "trips",
#' factorVariables = c("Year","season"),
#' numericVariables = NA,
#' EstimateBycatch = TRUE,
#' baseDir = getwd(),
#' runName = "SimulatedExample",
#' runDescription = "Example with simulated data",
#' common = "Simulated species",
#' sp = "Genus species",
#' reportType = "html"
#')}

bycatchSetup <- function(
    obsdat,
    logdat,
    yearVar,
    latitudeVar = NULL,
    longitudeVar = NULL,
    spatialBin = 1,
    obsEffort,
    logEffort,
    obsCatch,
    catchUnit,
    catchType,
    logNum=NA,
    sampleUnit,
    factorVariables,
    numericVariables,
    EstimateBycatch=TRUE,
    baseDir = getwd(),
    runName,
    runDescription,
    common,
    sp,
    reportType = "html"
){

  if(!dir.exists(baseDir)) stop(paste("Directory",baseDir,"does not exist."))
  if(is.null(logdat) & EstimateBycatch) stop("EstimateBycatch=TRUE requires logdat")
  if(!is.null(logdat) & !EstimateBycatch) {
    warning("EstimateBycatch=FALSE, so logdat will be ignored")
    logdat<-NULL
  }
  SampleUnits<-Year<-drop_na<-Catch<-Effort<-cpue<-pres<-Pos<-OUnit<-OEff<-Eff<-Units<-outDir<-NULL
    # drop_na: drops rows with missing values

  #Set global conditions
  theme_set(theme_bw()) #ggplot theme

  defaultW <- 0 # allow code to run with warnings showing as they happen
  options(warn=defaultW)

  # Set up Year variables
  obsdat<-obsdat %>% ungroup() %>%
    rename(Year=!!yearVar) # !! unquotes variable and extracts value, not name of the variable
  if(EstimateBycatch) {
    logdat<-logdat %>%  ungroup() %>%
      rename(Year=!!yearVar)
  }

  #Set up latitude and longitude variables if provided
  if(!is.null(latitudeVar) & !is.null(longitudeVar)) {
    obsdat<-obsdat %>%
      rename(Latitude=!!latitudeVar,Longitude=!!longitudeVar)
    if(EstimateBycatch) {
      logdat<-logdat %>%
        rename(Latitude=!!latitudeVar,Longitude=!!longitudeVar)
    }
  }
  # set up factor variables and numeric variables
  if(is.null(numericVariables)) numericVariables<-NA
  if(unique(!is.na(numericVariables))){
    allVarNames <- c(factorVariables,numericVariables)
  }else{
    allVarNames <- c(factorVariables)}
  allVarNames <- unique(c("Year",allVarNames))

  if(!all(allVarNames %in% names(obsdat)))
    stop(paste0("Variable ", allVarNames[!allVarNames%in% names(obsdat) ], " not found in observer data"))

  if(!all(allVarNames %in% names(logdat)) & EstimateBycatch)
    stop(paste0("Variable ", allVarNames[!allVarNames%in% names(logdat) ], " not found in logbook data"))


  #Set up data frames
  obsdat<-obsdat %>%
    rename(Effort=!!obsEffort) %>%
    mutate(across(all_of(factorVariables),factor))
   if(sum(!is.na(numericVariables))>0)
        obsdat<-obsdat %>%
        mutate(across(all_of(numericVariables),as.numeric2))

  # add here warning message about NAs in observer data
  if(any(is.na(obsdat[,c(allVarNames,"Effort")]))){
    na_counts<- colSums(is.na(obsdat[,c(allVarNames,"Effort")]))
    warning(paste0("NAs have been found in observer data in following columns:\n ",
                   paste(names(na_counts), na_counts, sep = ": ", collapse = ", "),
                  "\nThese rows will be dropped from all analyses."))
  }

  if(EstimateBycatch) {
    if(is.na(logNum))   {
      logdat<-mutate(logdat,SampleUnits=1)
      logNum<-"SampleUnits"
    }
    logdat<-logdat %>%
      rename(SampleUnits=!!logNum) %>%
      mutate(across(all_of(factorVariables),factor))
    if(logNum==logEffort)  #if logEffort and logNum are the same column, use mutate not rename
      logdat<-mutate(logdat,Effort=SampleUnits) else
        logdat<-rename(logdat,Effort=!!logEffort)
    if(sum(!is.na(numericVariables))>0)
      logdat<-logdat %>%
      mutate(across(all_of(numericVariables),as.numeric2))

    #Check that logdat includes at least as many sample units as logdat
    if(sum(logdat$SampleUnits)<nrow(obsdat))
       stop(paste("Number of",sampleUnit,"in logdat is less than number of rows in obsdat.
                  If logbook data is aggregated, check that logNum is set to the name of a
                  column with the number of",sampleUnit,"per row in logdat"))


    # add here warning message about NAs in logbook data
    if(any(is.na(logdat[,c(allVarNames,"Effort")]))){
      na_counts<- colSums(is.na(logdat[,c(allVarNames,"Effort")]))
      warning(paste0("NAs have been found in logbook data in following columns:\n ",
                     paste(names(na_counts), na_counts, sep = ": ", collapse = ", "),
                     "\nCheck what to do with these before continuing."))    }

  }
  # define startYear
  if(is.numeric(obsdat$Year) & "Year" %in% allVarNames) {
    startYear<-min(obsdat$Year)
  } else startYear<-min(as.numeric(as.character(obsdat$Year)))

  #Set up variables if looping over species
  numSp<-length(sp)
  if(numSp>1) {
    if(length(catchUnit)==1) catchUnit<-rep(catchUnit,numSp)
    if(length(catchType)==1) catchType<-rep(catchType,numSp)
  }

  #Set up directory for output
  tempRunName<-abbreviate(runName,minlength=10)
  outDir<-paste0(baseDir, paste0("/Output", tempRunName))
  if(!dir.exists(outDir)) dir.create(outDir)
  print(paste("Results will be printed to",outDir))

  #Make R objects to store analysis
  strataSum<-list()
  yearSum<-list()

  #Make lists to keep output, which will also be output as .pdf and .csv files for use in reports.
  dirname<-list()
  dat<-list()
  shortName<-list()

  #Loop through all species and print data summary and data checks. Note that records with NA in either catch or effort are excluded automatically
  for(run in 1:numSp) {
    shortName[run]<-paste0(abbreviate(common[run],minlength = 10),abbreviate(catchType[run],minlength = 5))
    dirname[[run]]<-paste0(outDir,"/",shortName[run],"/","Setup files/")
    print(paste("Folder for",common[run],catchType[run],"is",shortName[run]))
    if(!dir.exists(dirname[[run]])) dir.create(dirname[[run]],recursive = TRUE)

      tempvars<-c(allVarNames,"Effort","Catch")

    dat[[run]]<-obsdat %>%
      rename(Catch=!!obsCatch[run])%>%
      dplyr::select_at(all_of(tempvars)) %>%
      drop_na()   %>%
      mutate(cpue=Catch/Effort,
             log.cpue=log(Catch/Effort),
             pres=ifelse(cpue>0,1,0))

#    if(dim(dat[[run]])[1]<dim(obsdat)[1]) print(paste0("Removed ",dim(obsdat)[1]-dim(dat[[run]])[1]," rows with NA values for ",common[run]))

    #Make annual summary
    yearSum[[run]]<-MakeSummary(
      obsdatval = dat[[run]],
      logdatval = logdat,
      strataVars = "Year", #strataVars argument within MakeSummary function, not to be changed
      EstimateBycatch = EstimateBycatch,
      startYear = startYear
    )
    write.csv(yearSum[[run]],
              paste0(dirname[[run]],shortName[run],"DataSummary.csv"), row.names = FALSE)


    #Calculations at level of simple model
    strataSum[[run]]<-MakeSummary(
      obsdatval = dat[[run]],
      logdatval = logdat,
      strataVars = unique(c("Year",factorVariables)),
      EstimateBycatch = EstimateBycatch,
      startYear = startYear
    )
    write.csv(strataSum[[run]],
              paste0(dirname[[run]],shortName[run],"StrataSummary.csv"), row.names = FALSE)

  } #close loop for each spp

  #Create output list
  output<-list(

    #Inputs to bycatchDesign and bycatchFit
    bycatchInputs = list(
      obsdat = obsdat,
      logdat = logdat,
      yearVar = yearVar,
      latitudeVar = latitudeVar,
      longitudeVar = longitudeVar,
      spatialBin = spatialBin,
      obsEffort = obsEffort,
      logEffort = logEffort,
      obsCatch = obsCatch,
      catchUnit = catchUnit,
      catchType = catchType,
      logNum = logNum,
      sampleUnit = sampleUnit,
      factorVariables = factorVariables,
      numericVariables = numericVariables,
      EstimateBycatch =EstimateBycatch,
      baseDir = baseDir,
      outDir = outDir,
      dirname = dirname,
      runName = runName,
      runDescription = runDescription,
      common = common,
      sp = sp
    ),

    #Outputs from data processing
    bycatchOutputs = list(
      dat = dat,
      shortName = shortName,
      numSp = numSp,
      yearSum = yearSum,
      allVarNames = allVarNames,
      startYear = startYear,
      strataSum = strataSum
    )
  )

  saveRDS(output, file=paste0(outDir,"/", Sys.Date(),"_BycatchSetupSpecification.rds"))

  #Create report
  for(run in 1:numSp) {
    if(reportType == "html" || reportType == "both"){

      mkd<-tryCatch({
        system.file("Markdown", "printBycatchSetup.Rmd", package = "BycatchEstimator", mustWork = TRUE)
      },
        error = function(c) NULL
        )

      if(!is.null( mkd)){

      #Bill edit
      tempReport <- file.path(baseDir, "printBycatchSetup.Rmd")
      file.copy(mkd, tempReport, overwrite = TRUE)

      rmarkdown::render(tempReport, #Bill edit
                      params=list(outDir=outDir, run = run),
                      output_format = "html_document",
                      output_file = paste0(shortName[run], "DataChecks.html"),
                      output_dir=paste0(outDir,"/",shortName[run],"/"),
                      quiet = TRUE)

      }
    }

    if(reportType == "pdf" || reportType == "both"){

      mkd<-tryCatch({
        system.file("Markdown", "printBycatchSetup.Rmd", package = "BycatchEstimator", mustWork = TRUE)
      },
      error = function(c) NULL
      )

      if(!is.null( mkd)){

      #Bill edit
      tempReport <- file.path(baseDir, "printBycatchSetup.Rmd")
      file.copy(mkd, tempReport, overwrite = TRUE)

      tryCatch({
      rmarkdown::render(tempReport, #Bill edit
                      params=list(outDir=outDir, run = run),
                      output_format = "pdf_document",
                      output_file = paste0(shortName[run], "DataChecks.pdf"),
                      output_dir=paste0(outDir,"/",shortName[run],"/"),
                      quiet = TRUE)
      },
      error = function(e){
        message("PDF rendering failed, reverting to html.")
        rmarkdown::render(tempReport, #Bill edit
                          params=list(outDir=outDir, run = run),
                          output_format = "html_document",
                          output_file = paste0(shortName[run], " Data checks.html"),
                          output_dir=paste0(outDir,"/",shortName[run],"/"),
                          quiet = TRUE)
           })

          }


        }

    }

  #Clean up: delete the figures/ directory after rendering
  if(!is.null(mkd)) {
    unlink(tempReport)
    fig_dir <- file.path(baseDir, "figures")
    if (dir.exists(fig_dir)) {
      unlink(fig_dir, recursive = TRUE)
    }
  }

  return(output)

}



