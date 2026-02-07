iwbs <- function(formula,
                 data,
                 n_batches = 60,
                 n_knots = 3,
                 lambda = 0.1,
                 epsilon = 1e-5) {
  mf <- model.frame(formula = formula, data = data)
  y <- model.response(mf)
  
  mt <- attr(mf, "terms")
  
  X_raw <- model.matrix(mt, data = mf)
  
  if ("(Intercept)" %in% colnames(X_raw)) {
    X_raw <- X_raw[, colnames(X_raw) != "(Intercept)", drop = FALSE]
  }
  
  y <- as.numeric(y)
  X_mat <- as.matrix(X_raw)
  means <- colMeans(X_mat)
  sds <- apply(X_mat, 2, sd)
  keep_cols <- sds > 0
  X_mat <- X_mat[, keep_cols, drop = FALSE]
  means <- means[keep_cols]
  sds <- sds[keep_cols]
  
  Z <- scale(X_mat, center = means, scale = sds)
  N <- nrow(Z)
  batch_size <- floor(N * 0.7)
  models_list <- list()
  
  stability_scores <- numeric(n_batches)
  
  for (k in 1:n_batches) {
    idx <- sample(1:N, batch_size, replace = TRUE)
    oob_idx <- setdiff(1:N, idx)
    
    Z_sub <- Z[idx, , drop = FALSE]
    y_sub <- y[idx]
    
    knots_list <- lapply(1:ncol(Z_sub), function(d) {
      quantile(Z_sub[, d], probs = seq(0.25, 0.75, length.out = n_knots))
    })
    
    DM <- .create_design_matrix_internal(Z_sub, knots_list)
    
    XtX <- t(DM) %*% DM
    I <- diag(ncol(DM))
    
    beta <- tryCatch({
      solve(XtX + lambda * I) %*% (t(DM) %*% y_sub)
    }, error = function(e)
      return(rep(0, ncol(DM))))
    
    DM_r <- DM[-nrow(DM), , drop = FALSE]
    y_r <- y_sub[-length(y_sub)]
    
    beta_r <- tryCatch({
      solve((t(DM_r) %*% DM_r) + lambda * I) %*% (t(DM_r) %*% y_r)
    }, error = function(e)
      return(beta))
    
    instability <- sum((beta - beta_r)^2)
    stability_scores[k] <- instability
    
    stability_weight <- 1 / (instability + epsilon)
    
    if (length(oob_idx) > 0) {
      Z_oob <- Z[oob_idx, , drop = FALSE]
      y_oob <- y[oob_idx]
      DM_oob <- .create_design_matrix_internal(Z_oob, knots_list)
      preds_oob <- DM_oob %*% beta
      mse <- mean((y_oob - preds_oob)^2)
    } else {
      mse <- Inf
    }
    
    accuracy_weight <- exp(-mse / (var(y) + 1e-6))
    
    models_list[[k]] <- list(
      beta = beta,
      knots = knots_list,
      weight = stability_weight * accuracy_weight
    )
  }
  
  structure(
    list(
      ensemble = models_list,
      formula = formula,
      means = means,
      sds = sds,
      keep_cols = names(keep_cols[keep_cols]),
      terms = mt,
      \
      avg_instability = mean(stability_scores)
    ),
    class = "iwbs"
  )
}

.create_design_matrix_internal <- function(Z, knots_list) {
  dm_list <- list(matrix(
    1,
    nrow = nrow(Z),
    ncol = 1,
    dimnames = list(NULL, "Intercept")
  ))
  
  for (d in 1:ncol(Z)) {
    lin_term <- matrix(Z[, d], ncol = 1, dimnames = list(NULL, paste0("D", d, "_Lin")))
    
    dim_knots <- knots_list[[d]]
    
    splines_list <- lapply(seq_along(dim_knots), function(k) {
      mat <- cbind(pmax(0, Z[, d] - dim_knots[k]), pmax(0, dim_knots[k] - Z[, d]))
      colnames(mat) <- c(paste0("D", d, "_K", k, "_R"), paste0("D", d, "_K", k, "_L"))
      return(mat)
    })
    
    if (length(splines_list) > 0) {
      splines <- do.call(cbind, splines_list)
      dm_list[[d + 1]] <- cbind(lin_term, splines)
    } else {
      dm_list[[d + 1]] <- lin_term
    }
  }
  
  return(do.call(cbind, dm_list))
}

predict.iwbs <- function(object, newdata) {
  mf <- model.frame(delete.response(object$terms), newdata, na.action = na.pass)
  X_raw <- model.matrix(delete.response(object$terms), mf)
  
  if ("(Intercept)" %in% colnames(X_raw)) {
    X_raw <- X_raw[, colnames(X_raw) != "(Intercept)", drop = FALSE]
  }
  
  valid_cols <- intersect(colnames(X_raw), object$keep_cols)
  X_mat <- X_raw[, valid_cols, drop = FALSE]
  if (ncol(X_mat) != length(object$keep_cols)) {
    missing <- setdiff(object$keep_cols, colnames(X_mat))
    stop(paste(
      "New data is missing variables used in training:",
      paste(missing, collapse = ", ")
    ))
  }
  X_mat <- X_mat[, names(object$means), drop = FALSE]
  
  Z <- sweep(X_mat, 2, object$means, "-")
  Z <- sweep(Z, 2, object$sds, "/")
  
  n_samples <- nrow(Z)
  n_models <- length(object$ensemble)
  preds_mat <- matrix(0, n_samples, n_models)
  weights <- numeric(n_models)
  
  for (k in 1:n_models) {
    mod <- object$ensemble[[k]]
    DM <- .create_design_matrix_internal(Z, mod$knots)
    preds_mat[, k] <- DM %*% mod$beta
    weights[k] <- mod$weight
  }
  
  final_weights <- weights / sum(weights)
  y_pred <- as.vector(preds_mat %*% final_weights)
  return(y_pred)
}
