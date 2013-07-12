formatGenomicPosition <- function( x, unit = "Mb", divisor = 1000000, digits = 3, nsmall = 1 ){
  return(
    sapply(
      strsplit(x, split=":"),
      function(x) paste(
                    format(
                      as.numeric(x[1])/divisor,
                      digits = digits,
                      nsmall=nsmall), unit, sep = ""))
    )}
