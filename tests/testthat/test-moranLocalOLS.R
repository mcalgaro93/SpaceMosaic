test_that("local OLS moments match explicit quadratic forms", {
  set.seed(81)
  n <- 16L
  xy <- matrix(runif(2*n), ncol = 2)
  X <- model.matrix(~ x, data.frame(x = xy[,1]))
  Q <- qr.Q(qr(X)); P <- diag(n) - tcrossprod(Q)
  nu <- n - ncol(Q)
  for (k in c(2L, n-1L)) {
    W <- SpaceMosaic:::.buildContiguityGraph(xy, k)
    actual <- SpaceMosaic:::.moranLocalOLSMoments(W, X)
    for (i in seq_len(n)) {
      unit <- diag(n)[, i]; w <- as.numeric(W[i, ])
      A <- (outer(unit, w) + outer(w, unit))/2
      PA <- P %*% A; tr <- sum(diag(PA))
      expect_equal(actual$expected[i], n*tr/nu)
      expect_equal(actual$variance[i], n^2*2/(nu*(nu+2)) *
        (sum(diag(PA %*% PA))-tr^2/nu))
    }
    global <- SpaceMosaic:::.moranOLSMoments(W, X)
    expect_equal(sum(actual$expected)/sum(W), global$expected)
    if (k == n-1L) {
      expect_equal(global$variance, 0)
      expect_true(all(actual$variance > 0))
    }
  }
})

test_that("local moments agree with Gaussian simulation", {
  set.seed(94)
  n <- 15L
  xy <- matrix(runif(2*n), ncol = 2)
  X <- cbind(1, xy[,1]); Q <- qr.Q(qr(X))
  W <- SpaceMosaic:::.buildContiguityGraph(xy, 2)
  moments <- SpaceMosaic:::.moranLocalOLSMoments(W, X)
  e <- matrix(rnorm(n*20000), nrow = n)
  e <- e-Q %*% crossprod(Q,e)
  observed <- n*e*as.matrix(W %*% e)/rep(colSums(e*e), each=n)
  expect_lt(mean(abs(rowMeans(observed)-moments$expected)/sqrt(moments$variance)), .03)
  expect_lt(mean(abs(apply(observed,1,var)/moments$variance-1)), .06)
})

test_that("local OLS inference preserves diagnostics and applies requested tails", {
  set.seed(7)
  df <- data.frame(x = rnorm(30))
  X <- model.matrix(~ ., df)
  xy <- matrix(runif(60), ncol = 2)
  e <- lm.fit(X, cbind(a = rnorm(30), b = rnorm(30)))$residuals
  descriptive <- getMoranLocal(e, xy, k=3, verbose=FALSE)
  expect_true(all(descriptive$inference_status == "not requested"))
  expect_true(all(is.na(descriptive$p_value)))
  for (alternative in c("two.sided", "greater", "less")) {
    actual <- getMoranLocal(e, xy, k=3, inference_method="ols", df=df,
                             alternative=alternative, verbose=FALSE)
    old <- setdiff(names(descriptive), c("expected", "variance", "z_score",
      "p_value", "p_adjusted", "inference_status", "inference_method", "alternative"))
    expect_identical(actual[old], descriptive[old])
    expect_true(all(actual$inference_status == "ok"))
    expect_equal(actual$expected[1:30], actual$expected[31:60])
    expect_equal(actual$variance[1:30], actual$variance[31:60])
    z <- (actual$local_i-actual$expected)/sqrt(actual$variance)
    expect_equal(actual$z_score, z)
    expected_p <- switch(alternative,
      two.sided=2*pnorm(abs(z),lower.tail=FALSE),
      greater=pnorm(z,lower.tail=FALSE), less=pnorm(z))
    expect_equal(actual$p_value, expected_p)
    expect_equal(actual$p_adjusted, p.adjust(expected_p,"BH"))
  }
  redundant <- getMoranLocal(e, xy, k=3, inference_method="ols",
    df=transform(df, duplicate=2*x), alternative="less", verbose=FALSE)
  expect_equal(redundant$variance, actual$variance)
  expect_equal(redundant$p_value, actual$p_value)
})

test_that("local inference failures preserve descriptive status", {
  n <- 8
  df <- data.frame(singleton=c(1,rep(0,n-1)))
  X <- model.matrix(~ ., df)
  xy <- cbind(1:n,0)
  e <- lm.fit(X,sin(1:n))$residuals
  actual <- getMoranLocal(e,xy,k=2,inference_method="ols",df=df,verbose=FALSE)
  expect_true(all(actual$status == "ok"))
  expect_identical(actual$inference_status[1], "zero null variance")
  expect_true(is.na(actual$p_value[1]))
  expect_equal(actual$variance[1],0)
  incompatible <- getMoranLocal(e+1,xy,k=2,inference_method="ols",df=df,verbose=FALSE)
  expect_true(all(incompatible$inference_status == "residuals incompatible with design"))
  expect_true(all(is.na(incompatible$p_value)))
  expect_true(all(incompatible$status == "ok"))
  exhausted <- getMoranLocal(e,xy,k=2,inference_method="ols",
                             df=as.data.frame(diag(n)),verbose=FALSE)
  expect_true(all(exhausted$inference_status == "no residual degrees of freedom"))
  one <- SpaceMosaic:::.moranLocalOLSMoments(
    SpaceMosaic:::.buildContiguityGraph(xy,2),cbind(1,diag(n)[,1:(n-2)]))
  expect_true(all(one$variance == 0))
})

test_that("local adjustment respects cells, genes, patches and missing assignments", {
  set.seed(8)
  df <- data.frame(x=rep(1:10,2))
  patch <- rep(c("a","b"),each=10); patch[20] <- NA
  xy <- cbind(1:20,0)
  e <- matrix(NA_real_,20,2,dimnames=list(NULL,c("a","b")))
  for (i in split(which(!is.na(patch)),patch[!is.na(patch)])) {
    e[i,] <- lm.fit(model.matrix(~ .,df[i,,drop=FALSE]),
                    cbind(sin(i),cos(i)))$residuals
  }
  for (scope in c("global","gene","patch")) {
    actual <- getMoranLocal(e,xy,patch,k=2,inference_method="ols",df=df,
                             adjustment_scope=scope,verbose=FALSE)
    groups <- switch(scope, global=rep("all",nrow(actual)),
                     gene=actual$gene,patch=actual$patch)
    for (group in unique(groups[!is.na(groups)])) {
      i <- which(!is.na(groups) & groups==group & !is.na(actual$p_value))
      expect_equal(actual$p_adjusted[i],p.adjust(actual$p_value[i],"BH"))
    }
    expect_true(all(is.na(actual$p_adjusted[is.na(actual$patch)])))
    expect_true(all(actual$inference_status[is.na(actual$patch)] == "unassigned cell"))
  }
})

test_that("local OLS validates predictors and wrapper arguments", {
  df <- data.frame(x=1:12)
  xy <- cbind(1:12,0)
  e <- lm(sin(1:12) ~ .,df)$residuals
  expect_error(getMoranLocal(e,xy,inference_method="ols"),"df must be")
  expect_error(getMoranLocal(e,xy,df=df),"only used")
  expect_error(getMoranLocal(e,xy,inference_method="ols",df=df[-1,,drop=FALSE]),"df must be")
  bad <- df; bad$x[1] <- NA
  expect_error(getMoranLocal(e,xy,k=2,inference_method="ols",df=bad,verbose=FALSE),"missing values")
  spe <- SpatialExperiment::SpatialExperiment(assays=list(residuals=matrix(e,nrow=1,
    dimnames=list("gene",NULL))),spatialCoords=xy,
    colData=S4Vectors::DataFrame(patch=rep("all",12),x=df$x))
  actual <- getMoranLocal.spe(spe,k=2,inference_method="ols",predictor_cols="x",verbose=FALSE)
  reference <- getMoranLocal(matrix(e,ncol=1,dimnames=list(NULL,"gene")),xy,k=2,
    inference_method="ols",df=df,verbose=FALSE)
  expect_equal(actual,reference)
  expect_error(getMoranLocal.spe(spe,inference_method="ols"),"predictor_cols must be")
  expect_error(getMoranLocal.spe(spe,inference_method="ols",predictor_cols="missing"),"not columns")
  expect_error(getMoranLocal.spe(spe,predictor_cols="x"),"only used")
  intercept <- getMoranLocal(e,xy,k=2,inference_method="ols",
                            df=data.frame(row.names=1:12),verbose=FALSE)
  expect_true(all(intercept$inference_status == "ok"))
})
