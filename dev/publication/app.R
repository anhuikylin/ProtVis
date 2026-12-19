source("dev/publication/load.R")
options(shiny.maxRequestSize = 100*1024^2)
if (dir.exists("../inputs") && !nzchar(Sys.getenv("PROTVIS_STUDY_DIR")))
  Sys.setenv(PROTVIS_STUDY_DIR=normalizePath("../inputs"))
shiny::runApp(shiny::shinyApp(shiny::fluidPage(.pv_pub_ui("publication")),
  function(input,output,session) { .pv_pub_server("publication") }),
  host="127.0.0.1",port=as.integer(Sys.getenv("PROTVIS_PORT","3857")),launch.browser=FALSE)
