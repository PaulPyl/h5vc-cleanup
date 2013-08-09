library(shiny)
library(rhdf5)
tallyFile = "example.tally.hfs5"
studies = subset( h5ls(tallyFile), otype == "H5I_GROUP" & group == "/" )$name
chroms = lapply( studies, function(study) subset( h5ls(tallyFile), otype == "H5I_GROUP" & group == paste( "/", study, sep = "" ) )$name )
names(chroms) = studies

load("example.tally.calls.RDa")

runApp()
