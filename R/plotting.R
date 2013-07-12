## Old implementation using polygon
## mismatchPlot <- function( data, sampledata, samples ){
##   par(mfrow=c(length(samples),1))
##   base_cols = c( "#75D575", "#D57575", "#7575D5", "#D5D575","#35A535", "#A53535", "#3535A5", "#A5A535" )
##   for( sample_id in samples ){
##     sample_column = sampledata$Column[ sampledata$Sample == sample_id ]
##     counts = data$Count[ ,,,sample_column ]
##     coverage = data$Coverages[,,sample_column]
##     deletions = data$Deletions[,,sample_column]
##     npos = dim(coverage)[2]
##     posseq = seq( 1, npos ) - as.integer(npos / 2)
##     start = posseq[1]
##     end = posseq[length(posseq)]
##     plot( NULL, ylim = c( min( -1*coverage[2,] ) - 10, max(coverage[1,]) + 10 ), xlim=c( start, end ), ylab = sample_id )
##     polygon( c( rep(posseq, each=2), end, end ), c( 0, rep(    coverage[1,], each=2), 0 ), col = "#C5C5C5", border=NA )
##     polygon( c( rep(posseq, each=2), end, end ), c( 0, rep( -1*coverage[2,], each=2), 0 ), col = "#C5C5C5", border=NA )
##     abline( v = c(0,1))
##     baseline = matrix( 0, nrow = 2, ncol = length(posseq) )
##     for( base_id in 5:8 ){
##       polygon( c( rep( posseq, each=2 ), end, end ), c( 0, rep(    counts[base_id,1,], each = 2 ), 0 ), col = base_cols[base_id], border=NA )
##       baseline[1,] = baseline[1,] + counts[base_id,1,]
##       polygon( c( rep( posseq, each=2 ), end, end ), c( 0, rep( -1*counts[base_id,2,], each = 2 ), 0 ), col = base_cols[base_id], border=NA )
##       baseline[2,] = baseline[2,] + counts[base_id,2,]
##     }
##   }
## }

mismatchPlot <- function( data, sampledata, samples, windowsize, position ){
  require( ggplot2 )
  require( reshape )
  sample_columns = sapply( samples, function(x) sampledata$Column[ sampledata$Sample == x ] )
  cvg = melt( data$Coverages[ ,,sample_columns ] ) 
  colnames(cvg) <- c("Strand", "Position", "Sample", "Coverage")
  cvg$Sample = samples[ cvg$Sample ]
  cvg$Coverage[cvg$Strand == 2] <- -1*cvg$Coverage[cvg$Strand == 2]
  counts = melt( data$Counts[ ,,,sample_columns ] )
  colnames(counts) <- c("Base", "Strand", "Position", "Sample", "Count")
  counts$Sample = samples[ counts$Sample ]
  for( i in 1:4 ){
    counts$Count[ counts$Base == i ] = counts$Count[ counts$Base == i ] + counts$Count[ counts$Base == i + 8 ]
  }
  counts = subset(counts, Base %in% 1:8)
  plot_bases <- c( "A_lq", "C_lq", "G_lq", "T_lq", "A", "C", "G", "T" )
  counts$Base = plot_bases[counts$Base]
  counts$Base = factor( counts$Base, levels = c("A_lq", "C_lq", "G_lq", "T_lq", "A", "C", "G", "T") )
  cvg$Position = cvg$Position - windowsize
  counts$Position = counts$Position - windowsize
  #calculate the stacking
  counts$Bottom = 0
  tmp = rep(0, 2*windowsize )
  for( sample in unique( counts$Sample ) ){
    for( strand in 1:2 ){
      for( b in levels(counts$Base) ){
        ss =  subset( counts, Strand == strand & Base == b & counts$Sample == sample )$Count
        counts$Count[ counts$Strand == strand & counts$Base == b & counts$Sample == sample ] = counts$Count[ counts$Strand == strand & counts$Base == b & counts$Sample == sample ] + tmp
        counts$Bottom[ counts$Strand == strand & counts$Base == b & counts$Sample == sample ] = tmp
        tmp = tmp + ss
      }
      tmp = rep(0, 2*windowsize )
    }
  }
  counts$Count[counts$Strand == 2] <- -1*counts$Count[counts$Strand == 2]
  counts$Bottom[counts$Strand == 2] <- -1*counts$Bottom[counts$Strand == 2]
  ggplot( cvg ) +
    geom_rect(data = cvg, aes(xmin=Position, xmax=Position +1, ymax=Coverage, ymin = 0), fill="#C5C5C5") +
    geom_rect( data = counts, aes( xmin=Position, xmax=Position +1, ymin = Bottom, ymax=Count, fill = Base ) ) +
    scale_fill_manual( breaks = c("A_lq", "C_lq", "G_lq", "T_lq", "A", "C", "G", "T"), values = c("#75D575", "#D57575", "#7575D5", "#D5D575", "#15D515", "#D51515", "#1515D5", "#D5D515") ) +
    geom_hline( aes( yintercept = 0 ), colour = "#555555" ) +
    geom_vline( aes( xintercept = 0:1 ), colour = "#555555" ) +
    scale_x_continuous(
         breaks = c( seq( -1*windowsize, -10, 10 ), 0, seq( 10, windowsize, 10 ) ),
         labels = paste( c( seq( -1*windowsize, -10, 10 ), position, seq( 10, windowsize, 10 ) ) )
         ) +
    facet_wrap( ~ Sample, ncol = 1 )
}
