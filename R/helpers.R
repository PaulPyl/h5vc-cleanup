formatGenomicPosition <- function( x, unit = "Mb", divisor = 1000000, digits = 3, nsmall = 1 ){
  x = as.character(x)
  return(
    sapply(
      strsplit(x, split=":"),
      function(y) paste(
                    format(
                      as.numeric(y[1])/divisor,
                      digits = digits,
                      nsmall=nsmall), unit, sep = ""))
    )}
