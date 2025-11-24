library(pracma)
library(cubature)
library(rmutil)
library(fields)
library(mvnfast)
library(purrr)
library(furrr)
library(pals)
library(tictoc)
library(future)
library(future.apply)

# squared exponential
exponential_cov <- function(d, length_scale, sigma_2 = 1, alpha = 0) {
  d <- Reduce(`+`, Map(function(di, li) di^2 / li, d, length_scale))
  sigma_2 * exp(-d / 2)
}
#general matern
matern_kernel <- function(d1, d2, d3, length_scale, sigma_2, alpha){
  d <- Reduce(`+`, Map(function(di, li) di / li, d, length_scale))
  d[d == 0] <- 1e-10
  b <- besselK(sqrt(2 * alpha)*d, alpha)
  c <- (sqrt(2 * alpha)*d)^alpha
  a <- 2^(1-alpha) / gamma(alpha)
  return(sigma_2 * a * c * b)
}
#matern 32
matern32_kernel <- function(d1, d2, d3, length_scale, sigma_2, alpha){
  d <- Reduce(`+`, Map(function(di, li) di / li, d, length_scale))
  b <- 1+sqrt(3)*d
  a <- exp(-sqrt(3)*d)
  return(sigma_2 * a * b)
}
#matern 52
matern52_kernel <- function(d1, d2, d3, length_scale, sigma_2, alpha){
  d <- Reduce(`+`, Map(function(di, li) di / li, d, length_scale))
  b <- 1 + sqrt(5)*d + 5/3*d^2
  a <- exp(-sqrt(5)*d)
  return(sigma_2 * a * b)
}

# likelihood ratio for IPP
lik_ratio <- function(index_loc, gp_new, gp_old, Y){
  # browser()
  w_new <- exp(gp_new[1,unlist(index_loc)])
  w_old <- exp(gp_old[1,unlist(index_loc)])
  
  log_ratio <- Y * (log(w_new) - log(1 + w_new)- 
                      log(w_old) + log(1 + w_old)) + 
    (1 - Y) * (-log(1 + w_new) + log(1 + w_old))
  
  return(min(1, exp(sum(log_ratio))))
}


# anisotropic propsal for length scale
ind_isotropic_proposal <- function(d_list, gp_cur, length_scale, index,
                                     sigma_2, alpha, Chol, 
                                     mu, kernel, jitter, gamma1, gamma2, adapt_cov){
  
  length_scale_prop <- length_scale
  length_scale_prop[index] <- exp(log(length_scale[index]) + rnorm(1, 0, adapt_cov[index])) 
  
  sigma_prop2 <- kernel(d_list, length_scale_prop, sigma_2, alpha) + jitter 
  Chol2 <- Matrix::chol(sigma_prop2)
  
  MH_acc <- ((2*gamma1  - 1) * log(length_scale_prop[index])) -  
    gamma2 * (length_scale_prop[index] ^2) -
    ((2 * gamma1 - 1) * log(length_scale[index] )) +  
    gamma2*(length_scale[index] ^ 2) + 
    dmvn(gp_cur[1,], mu, sigma = Chol2, isChol = TRUE, log = TRUE) -
    dmvn(gp_cur[1,], mu, sigma = Chol, isChol = TRUE, log = TRUE) + 
    dlnorm(length_scale[index], log(length_scale_prop[index]), adapt_cov[index], log = TRUE) -
    dlnorm(length_scale_prop[index], log(length_scale[index]), adapt_cov[index], log = TRUE) 
  
  if(runif(1,0,1) < min(1, exp(MH_acc))){
    length_scale_j <- length_scale_prop[index]
    Chol <- Chol2
  }else{
    length_scale_j <- length_scale[index]
  }
  return(list(length_scale_j, Chol))
}


Adapt_pCN <- function(run_name, niter, 
                      Y, X, 
                      discretization, kernel, 
                      beta, gamma1, gamma2, 
                      shape, rate,
                      index_loc = NA,
                      alpha = 1, sigma_2 = 1){
  
  # browser()
  P <- length(X)
  K <- dim(discretization)[1]
  jitter <- 1e-10 * diag(1,K) 
  
  d_list <- lapply(seq_len(ncol(discretization)), function(j) {
    outer(discretization[, j], discretization[, j], FUN = function(a, b) abs(a - b))
  })
  
  # indices of the discretization closest to the covariate values over the whole observation window
  index_loc <- apply(do.call(cbind, X), 1, 
                     function(w) {which.min(
                       rowSums((discretization -
                                  matrix(w, nrow = nrow(discretization), ncol = length(X), byrow = TRUE))^2)
                     )
                     })
  
  N <- length(Y)
  
  # browser()
  folder = paste(run_name, N, sep = "_")
  
  if(!dir.exists(folder)){
    dir.create(folder)
  }
  setwd(folder)
  
  file.create(description = "Post_intens.csv")
  file.create(description = "Post_ls.csv")
  
  intens <- file(description = "Post_intens.csv", open = "a")
  LS <- file(description = "Post_ls.csv", open = "a")
  
  length_scale <- as.vector(rgamma(P, shape = gamma1, rate = gamma2))
  
  while(any(length_scale>1 | length_scale<0.05)){
    length_scale <- as.vector(rgamma(P, shape = gamma1, rate = gamma2))
  }
  mean_ls <- length_scale
  cov_ls <- rep(0,P)
  
  mu <- rep(0, K)
  
  Cov <- kernel(d_list, length_scale, sigma_2, alpha) + jitter
  Chol <- Matrix::chol(Cov)
  gp_cur <- rnorm(n = K, mean = 0, sd = 1) %*% Chol + mu
  
  # browser()
  Acc <- 0
  Bcc <- 0
  times <- c()
  for(i in 1:niter){
    # pCN proposal
    start <- proc.time()[3]
    gp_prior <- rnorm(n = K, mean = 0, sd = 1) %*% Chol + mu
    # proposal (log scale)
    gp_prop <- sqrt(1 - beta^2) * gp_cur + beta * gp_prior
    # likelihood ratio
    lr <- lik_ratio(index_loc, gp_prop, gp_cur, Y)
    if(runif(1,0,1) < lr){
      gp_cur <- gp_prop 
      Acc <- Acc+1
    }
    
    write.table(t(exp(gp_cur[1,])/(exp(gp_cur[1,]) + 1)), file = intens, sep=',', append = TRUE, quote = FALSE,
                col.names = FALSE, row.names = FALSE)
    
    
    # length_scale parameter update with independent prior
    if(i > niter/5){
      adapt_cov <- 2.4^2 * (cov_ls + rep(0.01,P)) 
    }else{
      adapt_cov <- rep(0.2,P)
    }
    

    length_scale_new <- rep(NA,P)
    Chol_list <- list()
    for(j in 1:P){
        res <- ind_isotropic_proposal(
          d_list, gp_cur, length_scale, j,
          sigma_2, alpha, Chol,
          mu, kernel, jitter, gamma1, gamma2, adapt_cov
        )

        length_scale_j <- res[[1]]
        Chol_j <- res[[2]]
        length_scale_new[j] <- length_scale_j
        Chol_list[[j]] <- Chol_j
      }

    # check which length scales updated and if Covaraince matrix has to be recomputed
    check <- (length_scale_new != length_scale)
    if(sum(check) == 1){
      Chol <- Chol_list[[which(check)]]
      Bcc <- Bcc +1
    }else if(sum(check) == 0){

    }else{
      Chol <- Matrix::chol(kernel(d_list, length_scale_new, sigma_2, alpha) + jitter)
      Bcc <- Bcc +1
    }
    
    length_scale <- length_scale_new
    
    mean_old <- mean_ls
    mean_ls <- 1/(i+1) * (i * mean_old + length_scale)
    cov_ls <- 1/i * ((i-1) * cov_ls + length_scale^2 + 
                       i * mean_old^2 - (i+1) * mean_ls^2) 
    
    write.table(t(length_scale), file = LS, sep=',', append = TRUE, quote = FALSE,
                col.names = FALSE, row.names = FALSE)
    
    cat(paste("\rIteration", i, "acc", round(Acc/i, 2), 
              round(Bcc/i, 2)))
    end <- proc.time()[3]
    times[i] <- end - start
  }
  assign("times", times, envir = .GlobalEnv)
  print(sum(times))
  close(intens)
  close(LS)
}

