test_that("significance opacity preserves colors, sizes, cells and scatter slope", {
  skip_if_not_installed("ggplot2")
  d <- getMoranLocal(c(-3,-2,-1,1,2,3),cbind(1:6,rep(0:1,3)),k=1,verbose=FALSE)
  d$p_adjusted <- c(.001,.05,NA,.2,.01,.4)
  d$p_value <- rep(.001,6)
  original <- d
  for (fun in list(plotMoranQuadrants,plotMoranScatter)) {
    plain_plot <- fun(d,alpha=.5)
    p <- fun(d,alpha=.5,significance_level=.05)
    expect_identical(p$data[names(d)],d)
    expect_identical(p$data$significant,c(TRUE,FALSE,NA,FALSE,TRUE,FALSE))
    expect_identical(p$data$significance[3],"Not tested")
    expect_equal(nrow(p$data),nrow(d))
    points <- tail(ggplot2::ggplot_build(p)$data,1)[[1]]
    expect_equal(nrow(points),nrow(d))
    plain_points <- tail(ggplot2::ggplot_build(plain_plot)$data,1)[[1]]
    expect_identical(points$fill,plain_points$fill)
    expect_identical(points$shape,plain_points$shape)
    expect_identical(points$size,plain_points$size)
    expect_equal(points$alpha,c(.5,.1,.1,.1,.5,.1))
    expect_null(p$labels$caption)
    expect_null(p$scales$get_scales("shape"))
    guide <- p$scales$get_scales("alpha")
    expect_match(guide$name,"p_adjusted < 0.05",fixed=TRUE)
    expect_identical(guide$limits,c("Significant","Not significant / not tested"))
    expect_equal(unname(guide$map(c("Significant","Not significant / not tested"))),c(.5,.1))
    expect_identical(as.character(p$data$significance_plot[c(2,3,4,6)]),
                     rep("Not significant / not tested",4))
    expect_true(all(points$shape == 21))
    raw <- fun(d,alpha=.5,significance_level=.05,p_column="p_value")
    expect_true(all(raw$data$significant))
    expect_equal(tail(ggplot2::ggplot_build(raw)$data,1)[[1]]$alpha,rep(.5,6))
  }
  plain <- ggplot2::ggplot_build(plotMoranScatter(d))
  emphasized <- ggplot2::ggplot_build(plotMoranScatter(d,significance_level=.05))
  expect_identical(emphasized$data[[3]]$slope,plain$data[[3]]$slope)
  expect_identical(emphasized$data[[4]]$x,plain$data[[4]]$x)
  expect_identical(emphasized$data[[4]]$y,plain$data[[4]]$y)
  expect_identical(d,original)
})

test_that("significance opacity validates selection and dims missing tests", {
  skip_if_not_installed("ggplot2")
  d <- getMoranLocal(c(-3,-2,-1,1,2,3),cbind(1:6,0),k=1,verbose=FALSE)
  for (fun in list(plotMoranQuadrants,plotMoranScatter)) {
    for (invalid in list(0,1.1,NA_real_,Inf,"0.05",c(.01,.05))) {
      expect_error(fun(d,significance_level=invalid),"significance_level must be")
    }
    expect_error(fun(d,significance_level=.05,p_column="missing"),"p_column must name")
    bad <- d; bad$p_adjusted <- Inf
    expect_error(fun(bad,significance_level=.05),"p-value column must contain")
    p <- fun(d,alpha=.6,significance_level=.05)
    expect_true(all(is.na(p$data$significant)))
    points <- tail(ggplot2::ggplot_build(p)$data,1)[[1]]
    expect_equal(points$alpha,rep(.12,6))
    plain <- tail(ggplot2::ggplot_build(fun(d,alpha=.6))$data,1)[[1]]
    expect_identical(points$fill,plain$fill)
  }
})

test_that("combined panels collect one significance legend without captions", {
  skip_if_not_installed("ggplot2")
  skip_if_not_installed("patchwork")
  d <- getMoranLocal(c(-3,-2,-1,1,2,3),cbind(1:6,rep(0:1,3)),k=1,verbose=FALSE)
  d$p_adjusted <- c(.001,.05,NA,.2,.01,.4)
  functions <- list(plotMoranResiduals,plotMoranLocal,plotMoranQuadrants,plotMoranScatter)
  # Different maximum opacities still share the same relative-opacity guide.
  plots <- lapply(seq_along(functions),function(i) {
    if (i <= 2) functions[[i]](d,alpha=.25*i) else
      functions[[i]](d,alpha=.25*i,significance_level=.05)
  })
  combined <- patchwork::wrap_plots(plots,ncol=2,guides="collect") &
    ggplot2::theme(legend.position="bottom")
  # Rendering the grob measures text on a graphics device; use a null one so
  # that R does not open its default device, which writes Rplots.pdf.
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  grob <- expect_warning(patchwork::patchworkGrob(combined),NA)
  text_labels <- function(g) {
    c(if (inherits(g,"text")) as.character(g$label),
      unlist(lapply(g$grobs,text_labels),use.names=FALSE),
      unlist(lapply(g$children,text_labels),use.names=FALSE))
  }
  labels <- gsub("[[:space:]]+", " ", text_labels(grob))
  expect_equal(sum(labels=="Local significance (p_adjusted < 0.05)"),1)
  expect_equal(sum(labels=="Not significant / not tested"),1)
  # Opacity must not change the quadrant palette or its color legend.
  point_fills <- function(g) {
    c(if (inherits(g,"points")) g$gp$fill,
      unlist(lapply(g$grobs,point_fills),use.names=FALSE),
      unlist(lapply(g$children,point_fills),use.names=FALSE))
  }
  guides <- grob$grobs[grep("guide-box",grob$layout$name)]
  fills <- unlist(lapply(guides,point_fills),use.names=FALSE)
  palette <- SpaceMosaic:::.moranQuadrantColors()
  expect_true(all(toupper(unname(palette)) %in% toupper(substr(fills,1,7))))
  expect_true(all(vapply(plots,function(p) is.null(p$labels$caption),logical(1))))
})


test_that("continuous maps use constant opacity regardless of local p-values", {
  skip_if_not_installed("ggplot2")
  d <- getMoranLocal(c(-3,-2,-1,1,2,3),cbind(1:6,0),k=1,verbose=FALSE)
  d$p_adjusted <- c(.001,.05,NA,.2,.01,.4)
  for (fun in list(plotMoranResiduals,plotMoranLocal)) {
    p <- fun(d,alpha=.4)
    expect_identical(p$data[names(d)],d)
    expect_equal(tail(ggplot2::ggplot_build(p)$data,1)[[1]]$alpha,rep(.4,6))
    expect_null(p$scales$get_scales("alpha"))
    expect_error(fun(d,significance_level=.05),"unused argument")
    expect_error(fun(d,p_column="p_value"),"unused argument")
  }
})
