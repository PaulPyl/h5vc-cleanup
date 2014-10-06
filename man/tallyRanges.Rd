\name{tallyRanges}
\alias{tallyRanges}
\alias{tallyRangesToFile}
\alias{tallyRangesBatch}

\title{
Tallying function with a \code{GRanges} interface.
}
\description{
%%  ~~ A concise (1-5 lines) description of what the function does. ~~
}
\usage{
tallyRanges(bamfiles, ranges, reference, q = 25, ncycles = 10, max.depth = 1e+06, stratifyDeletions = FALSE)
tallyRangesToFile(tallyFile, study, bamfiles, ranges, reference, q = 25, ncycles = 0, max.depth=1e6, stratifyDeletions = FALSE)
tallyRangesBatch(tallyFile, study, bamfiles, ranges, reference, q = 25, ncycles = 10, max.depth=1e6, stratifyDeletions = FALSE, regID = "Tally", res = list("ncpus" = 2, "memory" = 24000, "queue"="research-rh6"), written = c(), wrfile = c(), waitTime = Inf)
}
\arguments{
  \item{bamfiles}{
Character vector giving the locations of the bam files to be tallied
}
  \item{ranges}{
A GRanges object describing the ranges that tallies shalle be generated in, e.g. the result of a call to \code{\link{binGenome}} or a set of exon or gene annotations provided by a \code{TxDB} object.
}
  \item{reference}{
  \code{BSgenome} object describing the reference genome that the alignments were made against.
}
  \item{q}{
  Read alignment quality cut-off.
}
  \item{ncycles}{
  Number of cycles from the front and back of the reads that should be considered unreliable for mismatch detection
}
  \item{max.depth}{
  Maximum depth of coverage to consider
}
  \item{stratifyDeletions}{
  Should deletions be stratified by sequencing cycle in the same way as mismatch counts are
}
  \item{stratifyInsertions}{
  Should deletions be stratified by sequencing cycle in the same way as mismatch counts are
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
function (bamfiles, ranges, reference, q = 25, ncycles = 10, 
    max.depth = 1e+06, stratifyDeletions = FALSE) 
{
    stopifnot(class(ranges) == "GRanges")
    stopifnot(class(reference) \%in\% c("BSgenome"))
    tmp = bplapply(seq_len(length(ranges)), function(rangeid) {
        tallyBAM(bamfiles, chr = seqnames(ranges)[rangeid], start(ranges)[rangeid], 
            end(ranges)[rangeid], q, ncycles, max.depth)
    })
    tmp <- bpmapply(prepareForHDF5, tmp, getSeq(reference, ranges), 
        MoreArgs = list(stratifyDeletions = stratifyDeletions), 
        SIMPLIFY = FALSE)
    return(tmp)
  }
}
% Add one or more standard keywords, see file 'KEYWORDS' in the
% R documentation directory.
\keyword{ ~kwd1 }
\keyword{ ~kwd2 }% __ONLY ONE__ keyword per line
