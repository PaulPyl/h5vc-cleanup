mismatchPlot <- function( data, sampledata, samples, windowsize, position ){
  require( ggplot2 )
  require( reshape )
  sample_columns = sapply( samples, function(x) sampledata$Column[ sampledata$Sample == x ] )
  cvg = melt( data$Coverages[ sample_columns,, ] ) 
  colnames(cvg) <- c("Sample", "Strand", "Position", "Coverage")
  cvg$Sample = samples[ cvg$Sample ]
  cvg$Coverage[cvg$Strand == 2] <- -1*cvg$Coverage[cvg$Strand == 2]
  counts = melt( data$Counts[ ,sample_columns,, ] )
  colnames(counts) <- c("Base", "Sample", "Strand", "Position", "Count")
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
    facet_wrap( ~ Sample, ncol = 1 ) +
    theme(axis.text.x  = element_text(angle=45, vjust=0.5, size = 12), legend.position = "top")
}
