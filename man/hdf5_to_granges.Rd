\name{hdf5_to_granges}
\alias{hdf5_to_granges}
%- Also NEED an '\alias' for EACH other topic documented here.
\title{
This function converts a call set from a hdf5 file into a granges object.
  %%  ~~function to do ... ~~
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
hdf5_to_granges(filename, alt_count_cutoff = 1)
}
%- maybe also 'usage' for other objects documented here.
\arguments{
  \item{filename}{
%%     ~~Describe \code{filename} here~~
}
  \item{alt_count_cutoff}{
%%     ~~Describe \code{alt_count_cutoff} here~~
}
}
\details{
%%  ~~ If necessary, more details than the description above ~~
}
\value{
%%  ~Describe the value returned
%%  If it is a LIST, use
%%  \item{comp1 }{Description of 'comp1'}
%%  \item{comp2 }{Description of 'comp2'}
%% ...
}
\references{
%% ~put references to the literature/web site here ~
}
\author{
%%  ~~who you are~~
}
\note{
%%  ~~further notes~~
}

%% ~Make other sections like Warning with \section{Warning }{....} ~

\seealso{
%% ~~objects to See Also as \code{\link{help}}, ~~~
}
\examples{
##---- Should be DIRECTLY executable !! ----
##-- ==>  Define data, use random,
##--	or do  help(data=index)  for the standard data sets.

## The function is currently defined as
function (filename, alt_count_cutoff = 1) 
{
    data = h5dump(filename)
    grlist = list()
    for (group in names(data)) {
        for (chrom in names(data[[group]])) {
            tmpdata = data[[group]][[chrom]]
            f = H5Fopen(filename)
            g = H5Gopen(f, paste("/", group, chrom, sep = "/"))
            if (H5Aexists(g, "SampleNames") & H5Aexists(g, "SampleColumns")) {
                a = H5Aopen(g, "SampleNames")
                sample_names = H5Aread(a)
                a = H5Aopen(g, "SampleColumns")
                sample_columns = as.numeric(H5Aread(a)) + 1
            }
            counts = tmpdata$Counts[5:8, , , ]
            counts = counts > alt_count_cutoff
            counts = counts[, 1, , ] & counts[, 2, , ]
            gr = GRanges(chrom, ranges = IRanges(start = tmpdata$Position + 
                1, width = 1))
            for (i in 1:dim(tmpdata$Coverages)[3]) {
                sample_cov = paste(sample_names[sample_columns][i], 
                  "Cov", sep = "_")
                values(gr)[[sample_cov]] <- rowSums(t(tmpdata$Coverages[, 
                  , sample_columns[i]]))
                sample_alt = paste(sample_names[sample_columns][i], 
                  "Alt", sep = "_")
                values(gr)[[sample_alt]] <- apply(counts[, , 
                  i], 2, function(y) {
                  w = which(y)
                  if (sum(y) == 0) {
                    b = c("None")
                  }
                  else {
                    b = bases[w]
                  }
                  paste(b, collapse = ",")
                })
            }
            gr$Reference = bases[tmpdata$Reference + 1]
            grlist[[paste(group, chrom, sep = "/")]] = gr
        }
    }
    return(GRangesList(grlist))
  }
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
