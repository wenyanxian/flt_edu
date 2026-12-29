# Shared typography for main figures and their supplements.
# Draw all layouts at a physical width of 10 inches, preserving aspect ratios.
fig_font <- "Times New Roman"
fig_scale <- 1
fig_unit <- function(x) grid::unit(x*fig_scale,"bigpts")
fig_device <- function(file,ext,w,h){
  fig_scale <<- 720/w
  height <- ceiling(h*fig_scale)/72
  if(ext=="pdf") grDevices::cairo_pdf(file,width=10,height=height,
       family=fig_font,bg="white") else
    grDevices::png(file,width=10,height=height,units="in",type="cairo",
       family=fig_font,res=600,bg="white")
}
# Zero marks a panel tag. Negative sizes request proportional scaling only.
# Preserve relative text sizes in the phenotype clouds and radial gene trees.
fig_size <- function(size){
  if(size<0) return(-size*fig_scale)
  if(size==0) return(12)
  scaled <- size*fig_scale
  if(scaled<5.4) return(6.5)
  if(scaled<6.2) return(7)
  if(scaled<7.8) return(7.5)
  if(scaled<9.4) return(8)
  9
}
fig_gp <- function(...,lwd=NULL,fontsize=NULL,fontfamily=fig_font){
  args <- list(...)
  if(!is.null(lwd)) args$lwd <- lwd*fig_scale
  if(!is.null(fontsize)){
    args$fontsize <- fig_size(fontsize)
    args$fontfamily <- fontfamily
  }
  do.call(grid::gpar,args)
}
